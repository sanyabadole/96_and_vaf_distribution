#!/usr/bin/env python3
"""
Make a Battenberg report (purity, ploidy, copy-number stats and plots) for a
list of Isabl tumour system ids.

For each system id in the input file:
  1. Ask the Isabl API for the newest BATTENBERG analysis whose target is that
     id, of any version (read-only GET requests; nothing in Isabl is
     modified). REJECTED analyses are ignored.
  2. Pick the report type from the analysis status:
       SUCCEEDED    -> <id>.battenberg_final       read from <analysis dir>/
       IN_PROGRESS  -> <id>.battenberg_intermediate read from
                                                    <analysis dir>/tmpBattenberg/
     Any other status (FAILED, STARTED, ...) makes no report; the reason is
     written to battenberg_summary.tsv.
  3. Read the stats:
       purity, ploidy, psi    <id>_purity_ploidy.txt (3.0.0), else the
                              FRAC_GENOME row of *_rho_and_psi.txt (1.4.0)
       segment stats          <id>_subclones.txt: segments, fraction of the
                              genome altered (FGA), whole-genome doubling,
                              ploidy from the segments, subclonal fraction
  4. Collect the plots: genome-wide copy number, Battenberg profiles, the
     distance plot, the tumour and germline raw data, and one plot per
     chromosome. A plot that isn't there is listed as missing in the report.
  5. Write into <outdir>/<id>/:
       <id>.battenberg_final.html / .pdf          (or battenberg_intermediate)
     (both formats by default; --format html or --format pdf for one)
  6. Write <outdir>/battenberg_summary.tsv with one row per id.

Both Battenberg 3.0.0 (nf-battenberg) and 1.4.0 (cgpBattenberg) file names
are recognised. The HTML report is a single file with the plots embedded, so
it can be copied off the cluster and opened anywhere.

Safety:
  * Analysis files are only ever opened read-only.
  * Nothing is written outside <outdir>; ids are validated so they cannot
    escape it.
  * Existing reports are never overwritten unless --overwrite is given. Files
    are written to a temp name and atomically renamed.
  * One bad id never stops the others; exit code is 1 if any id failed.

Examples:
  # check the Isabl lookup first (writes only battenberg_summary.tsv)
  python isabl_battenberg_report.py ids.txt out_dir --dry-run
  # make the reports
  python isabl_battenberg_report.py ids.txt out_dir
  # rebuild reports that already exist (e.g. an intermediate after a refit)
  python isabl_battenberg_report.py ids.txt out_dir --overwrite
"""

import argparse
import base64
import csv
import datetime
import glob
import html
import os
import sys
import tempfile
import traceback

from isabl_snv_plots import SampleError, _umask_mode, log, read_ids

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #

REPORT_KIND = {"SUCCEEDED": "final", "IN_PROGRESS": "intermediate"}
CHROMOSOMES = [str(c) for c in range(1, 23)] + ["X", "Y"]
GENOME_LENGTH = 3.2e9    # same estimate as the isabl_apps FGA table
NA = ("", "NA", "NaN", "nan", ".")

# (title, list of glob patterns tried in order; {sid} is the tumour id).
# The first pattern that matches wins. 3.0.0 names come first, then 1.4.0.
MAIN_PLOTS = [
    ("Genome-wide copy number", ["{sid}_genomewide_cn.png", "*_genomewide_cn.png"]),
    ("Battenberg profile: subclones", ["{sid}_BattenbergProfile_subclones.png",
                                       "*_BattenbergProfile_subclones.png"]),
    ("Battenberg profile: average", ["{sid}_BattenbergProfile_average.png",
                                     "*_BattenbergProfile_average.png"]),
    ("Distance (purity/ploidy fit)", ["{sid}_distance.png", "{sid}_*distance.png"]),
    ("Tumour raw data", ["*.tumour.png", "*_Tumor*.png"]),
    ("Germline raw data", ["*.germline.png", "*_Germline*.png"]),
]


# --------------------------------------------------------------------------- #
# Isabl lookup (read-only)
# --------------------------------------------------------------------------- #


def find_analysis(sid, app_name, app_version):
    """Return (newest analysis, all non-REJECTED analyses) for target `sid`."""
    from isabl_cli import api  # imported lazily so --help works anywhere

    analyses = api.get_instances(
        "analyses",
        verbose=False,
        application__name=app_name,
        targets__system_id=sid,
    )
    if app_version:
        analyses = [a for a in analyses if a["application"]["version"] == app_version]
    analyses = [a for a in analyses if a["status"] != "REJECTED"]
    if not analyses:
        raise SampleError(f"no {app_name} analysis found with target {sid}")
    analyses.sort(key=lambda a: a["pk"])
    return analyses[-1], analyses


def describe(a):
    normals = ",".join(r["system_id"] for r in a.get("references") or []) or "-"
    return f"pk {a['pk']} v{a['application']['version']} {a['status']} vs {normals}"


# --------------------------------------------------------------------------- #
# Reading Battenberg outputs
# --------------------------------------------------------------------------- #


def first_match(directory, patterns, sid, exclude=("original",)):
    """First file in `directory` matching one of `patterns` (in order)."""
    sid_glob = glob.escape(sid)
    for pat in patterns:
        hits = sorted(
            p for p in glob.glob(os.path.join(directory, pat.format(sid=sid_glob)))
            if os.path.isfile(p) and not any(x in os.path.basename(p) for x in exclude)
        )
        if hits:
            return hits[0]
    return None


def _float(value):
    try:
        return None if value.strip() in NA else float(value)
    except ValueError:
        return None


def read_purity_ploidy(directory, sid):
    """Purity, ploidy and psi, and the file they came from.

    3.0.0 writes <sid>_purity_ploidy.txt (header `purity ploidy psi`, one
    row) with the profile ploidy. 1.4.0 only has *_rho_and_psi.txt, whose
    FRAC_GENOME row is: FRAC_GENOME rho psi ploidy distance is.best.
    """
    path = first_match(directory, ["{sid}_purity_ploidy.txt"], sid)
    if path:
        with open(path) as fh:
            row = next(csv.DictReader(fh, delimiter="\t"), None)
        if not row:
            raise SampleError(f"no data row in {path}")
        return {"purity": _float(row.get("purity", "")),
                "ploidy": _float(row.get("ploidy", "")),
                "psi": _float(row.get("psi", "")),
                "source": path}

    path = first_match(directory, ["{sid}_rho_and_psi.txt", "*_rho_and_psi.txt"], sid)
    if path:
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0].strip('"') == "FRAC_GENOME" and len(f) >= 5:
                    return {"purity": _float(f[1]), "psi": _float(f[2]),
                            "ploidy": _float(f[3]), "distance": _float(f[4]),
                            "source": path}
        raise SampleError(f"no FRAC_GENOME row in {path}")
    return None


def subclone_stats(path):
    """Segment stats from *_subclones.txt, matching isabl_apps' FGA table.

    Segments with NA copy number (3.0.0 masks states above its maximum) are
    left out. Sex chromosomes are left out of FGA, WGD and the segment
    ploidy, so a normal male chrX isn't counted as altered.
    """
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise SampleError(f"no segments in {path}")
    needed = ("chr", "startpos", "endpos", "nMaj1_A", "nMin1_A")
    missing = [c for c in needed if c not in rows[0]]
    if missing:
        raise SampleError(f"missing column(s) in {path}: {', '.join(missing)}")

    segs, na = [], 0
    for r in rows:
        maj, mnr = _float(r["nMaj1_A"]), _float(r["nMin1_A"])
        start, end = _float(r["startpos"]), _float(r["endpos"])
        if None in (maj, mnr, start, end):
            na += 1
            continue
        frac = _float(r.get("frac1_A", "") or "")
        segs.append((r["chr"].strip('"'), end - start, maj, mnr,
                     1.0 if frac is None else frac))

    auto = [s for s in segs if s[0] not in ("X", "Y", "chrX", "chrY")]
    auto_len = sum(s[1] for s in auto)
    stats = {"segments": len(rows), "segments_na": na}
    if not auto_len:
        return stats
    ploidy = sum(s[1] * (s[2] + s[3]) for s in auto) / auto_len
    loh = sum(s[1] for s in auto if s[3] == 0) / GENOME_LENGTH
    wgd = 2.9 - 2 * loh < ploidy
    normal = 2 if wgd else 1
    fga = sum(s[1] for s in auto if not (s[2] == normal and s[3] == normal)) / GENOME_LENGTH
    subclonal = sum(s[1] for s in auto if s[4] < 1) / auto_len
    stats.update(segment_ploidy=ploidy, loh=loh, wgd=wgd, fga=fga, subclonal=subclonal)
    return stats


def collect(directory, sid):
    """Stats and plot paths found in `directory`."""
    pp = read_purity_ploidy(directory, sid)
    sub = first_match(directory, ["{sid}_subclones.txt"], sid)
    main = [(title, first_match(directory, pats, sid)) for title, pats in MAIN_PLOTS]
    chroms = [(f"chr{c}", first_match(directory, [f"{{sid}}_subclones_chr{c}.png",
                                                   f"*_subclones_chr{c}.png"], sid))
              for c in CHROMOSOMES]
    # Y is never drawn by 3.0.0; don't list it as missing.
    chroms = [(c, p) for c, p in chroms if p or c != "chrY"]
    return {
        "pp": pp,
        "subclones": sub,
        "seg": subclone_stats(sub) if sub else None,
        "main": main,
        "chroms": chroms,
    }


# --------------------------------------------------------------------------- #
# Report content
# --------------------------------------------------------------------------- #


def _fmt(v, digits=3):
    if v is None:
        return "-"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return f"{v:.{digits}f}"
    return str(v)


def stats_rows(sid, analysis, kind, directory, data, others):
    """(label, value) pairs for the stats table, in display order."""
    pp = data["pp"] or {}
    seg = data["seg"] or {}
    rows = [
        ("Tumour", sid),
        ("Normal", ",".join(r["system_id"] for r in analysis.get("references") or []) or "-"),
        ("Report", f"battenberg {kind}"),
        ("Analysis", f"pk {analysis['pk']}, {analysis['application']['name']} "
                     f"v{analysis['application']['version']}, {analysis['status']}"),
        ("Files read from", directory),
        ("Purity", _fmt(pp.get("purity"))),
        ("Ploidy", _fmt(pp.get("ploidy"))),
        ("Psi", _fmt(pp.get("psi"))),
    ]
    if "distance" in pp:
        rows.append(("Distance", _fmt(pp.get("distance"))))
    rows.append(("Purity/ploidy from",
                 os.path.basename(pp["source"]) if pp else "not found"))
    if seg:
        rows += [
            ("Segments", f"{seg['segments']:,}"
             + (f" ({seg['segments_na']:,} with NA copy number, left out)"
                if seg["segments_na"] else "")),
            ("Ploidy from segments (autosomes)", _fmt(seg.get("segment_ploidy"))),
            ("Fraction of genome altered (FGA)", _fmt(seg.get("fga"))),
            ("Fraction of genome with LOH (minor CN 0)", _fmt(seg.get("loh"))),
            ("Whole-genome doubling", _fmt(seg.get("wgd"))),
            ("Fraction of autosomes subclonal", _fmt(seg.get("subclonal"))),
        ]
    else:
        rows.append(("Segments", "subclones.txt not found"))
    if len(others) > 1:
        rows.append(("Other analyses (not used)",
                     "; ".join(describe(a) for a in others if a is not analysis)))
    rows.append(("Generated", datetime.datetime.now().strftime("%Y-%m-%d %H:%M")))
    return rows


NOTES = {
    "final": "The analysis is SUCCEEDED: these are the files of the accepted "
             "solution that finalise published.",
    "intermediate": "The analysis is IN_PROGRESS: these are the files of the "
                    "latest attempt in tmpBattenberg/. The fit may still be "
                    "refitted or forced before finalise.",
}
STATS_NOTE = ("FGA, LOH, whole-genome doubling and the segment ploidy are computed "
              "from the clonal state (nMaj1_A, nMin1_A) of the autosomal segments, "
              "as in the isabl_apps fraction_genome_altered table (genome length "
              "3.2e9). A segment is subclonal when frac1_A < 1.")


# --------------------------------------------------------------------------- #
# Writers
# --------------------------------------------------------------------------- #


def _atomic_write(final_path, write):
    """Call write(tmp_path), then rename tmp over final_path."""
    d, base = os.path.split(final_path)
    fd, tmp = tempfile.mkstemp(prefix=f".{base}.", suffix=os.path.splitext(base)[1], dir=d)
    os.close(fd)
    try:
        write(tmp)
        os.chmod(tmp, _umask_mode())
        os.replace(tmp, final_path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


HTML_CSS = """
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;margin:24px auto;
max-width:1200px;padding:0 16px;color:#1f2328;line-height:1.45}
h1{font-size:22px;margin-bottom:4px}h2{font-size:17px;margin-top:32px;
border-bottom:1px solid #d0d7de;padding-bottom:4px}h3{font-size:14px;margin:18px 0 6px}
.tag{display:inline-block;padding:2px 8px;border-radius:10px;font-size:12px;
font-weight:600;color:#fff}.final{background:#1a7f37}.intermediate{background:#bf8700}
.note{color:#57606a;font-size:13px}table{border-collapse:collapse;font-size:14px}
td{padding:4px 14px 4px 0;vertical-align:top;border-bottom:1px solid #eaeef2}
td:first-child{color:#57606a;white-space:nowrap}code,.path{font-family:ui-monospace,
Menlo,monospace;font-size:12px;word-break:break-all}
img{max-width:100%;border:1px solid #eaeef2}.grid{display:grid;
grid-template-columns:repeat(auto-fill,minmax(360px,1fr));gap:12px}
.missing{color:#cf222e;font-size:13px}
"""


def _img_tag(path):
    with open(path, "rb") as fh:
        data = base64.b64encode(fh.read()).decode("ascii")
    return (f'<img src="data:image/png;base64,{data}" alt="{html.escape(os.path.basename(path))}">'
            f'<div class="path">{html.escape(os.path.basename(path))}</div>')


def write_html(path, sid, kind, rows, data):
    e = html.escape
    out = [
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
        "<meta name='viewport' content='width=device-width,initial-scale=1'>",
        f"<title>{e(sid)}: Battenberg {kind}</title><style>{HTML_CSS}</style></head><body>",
        f"<h1>{e(sid)}: Battenberg report <span class='tag {kind}'>{kind}</span></h1>",
        f"<p class='note'>{e(NOTES[kind])}</p>",
        "<h2>Stats</h2><table>",
    ]
    out += [f"<tr><td>{e(k)}</td><td>{e(v)}</td></tr>" for k, v in rows]
    out.append(f"</table><p class='note'>{e(STATS_NOTE)}</p>")

    out.append("<h2>Main plots</h2>")
    for title, p in data["main"]:
        out.append(f"<h3>{e(title)}</h3>")
        out.append(_img_tag(p) if p else "<div class='missing'>not found</div>")

    out.append("<h2>Per-chromosome plots</h2><div class='grid'>")
    for title, p in data["chroms"]:
        out.append(f"<div><h3>{e(title)}</h3>"
                   + (_img_tag(p) if p else "<div class='missing'>not found</div>")
                   + "</div>")
    out.append("</div></body></html>\n")

    def write(tmp):
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write("\n".join(out))
    _atomic_write(path, write)


def write_pdf(path, sid, kind, rows, data):
    import textwrap

    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    a4 = (8.27, 11.69)
    color = {"final": "#1a7f37", "intermediate": "#bf8700"}[kind]

    def stats_page(pdf):
        fig = plt.figure(figsize=a4)
        fig.text(0.07, 0.95, f"{sid}: Battenberg report", fontsize=16, weight="bold")
        fig.text(0.07, 0.925, kind.upper(), fontsize=11, weight="bold", color=color)
        fig.text(0.07, 0.90, "\n".join(textwrap.wrap(NOTES[kind], 95)),
                 fontsize=8, color="#57606a", va="top")
        y = 0.85
        for k, v in rows:
            lines = textwrap.wrap(str(v), 62) or ["-"]
            fig.text(0.07, y, k, fontsize=9, color="#57606a", va="top")
            fig.text(0.43, y, "\n".join(lines), fontsize=9, va="top",
                     family="monospace" if k == "Files read from" else None)
            y -= 0.022 * len(lines) + 0.006
        fig.text(0.07, y - 0.01, "\n".join(textwrap.wrap(STATS_NOTE, 95)),
                 fontsize=8, color="#57606a", va="top")
        pdf.savefig(fig)
        plt.close(fig)

    def image_page(pdf, items, ncols):
        """items: list of (title, path or None) laid out on one A4 page."""
        nrows = -(-len(items) // ncols)
        fig, axes = plt.subplots(nrows, ncols, figsize=a4, squeeze=False)
        for ax in axes.flat:
            ax.axis("off")
        for ax, (title, p) in zip(axes.flat, items):
            ax.set_title(title, fontsize=9, loc="left")
            if p:
                ax.imshow(plt.imread(p))
            else:
                ax.text(0.5, 0.5, "not found", ha="center", va="center",
                        color="#cf222e", transform=ax.transAxes)
        fig.suptitle(f"{sid}: Battenberg {kind}", fontsize=10, x=0.07, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        pdf.savefig(fig)
        plt.close(fig)

    def write(tmp):
        with PdfPages(tmp) as pdf:
            stats_page(pdf)
            for i in range(0, len(data["main"]), 2):        # 2 big plots per page
                image_page(pdf, data["main"][i:i + 2], 1)
            for i in range(0, len(data["chroms"]), 8):      # 8 chromosomes per page
                image_page(pdf, data["chroms"][i:i + 8], 2)
    _atomic_write(path, write)


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #


def run_one(sid, args):
    sample_dir = os.path.join(args.outdir, sid)
    if os.path.dirname(os.path.realpath(sample_dir)) != os.path.realpath(args.outdir):
        raise SampleError(f"refusing to write outside {args.outdir}")

    analysis, others = find_analysis(sid, args.app_name, args.app_version)
    status = analysis["status"]
    kind = REPORT_KIND.get(status)
    if kind is None:
        return ("SKIPPED", "", f"newest analysis is {status}, not SUCCEEDED or "
                f"IN_PROGRESS: {describe(analysis)}")

    storage = analysis["storage_url"]
    directory = storage if status == "SUCCEEDED" else os.path.join(storage, "tmpBattenberg")
    if not os.path.isdir(directory):
        raise SampleError(f"directory not found: {directory}")
    log(f"  {sid}: {describe(analysis)} -> {directory}")

    base = os.path.join(sample_dir, f"{sid}.battenberg_{kind}")
    outputs = [f"{base}.{e}" for e in args.exts]
    if not args.overwrite and all(os.path.exists(p) for p in outputs):
        return "SKIPPED", directory, f"{kind} report exists (use --overwrite to redo)"
    if args.dry_run:
        return "DRY_RUN", directory, f"would write battenberg_{kind}; {describe(analysis)}"

    data = collect(directory, sid)
    found = [p for _, p in data["main"] + data["chroms"] if p]
    if not data["pp"] and not data["subclones"] and not found:
        raise SampleError(f"no Battenberg outputs found in {directory}")

    os.makedirs(sample_dir, exist_ok=True)
    rows = stats_rows(sid, analysis, kind, directory, data, others)
    if "html" in args.exts:
        write_html(f"{base}.html", sid, kind, rows, data)
    if "pdf" in args.exts:
        write_pdf(f"{base}.pdf", sid, kind, rows, data)

    pp, seg = data["pp"] or {}, data["seg"] or {}
    missing = [t for t, p in data["main"] + data["chroms"] if not p]
    msg = (f"report=battenberg_{kind} analysis_pk={analysis['pk']} "
           f"version={analysis['application']['version']} "
           f"purity={_fmt(pp.get('purity'))} ploidy={_fmt(pp.get('ploidy'))} "
           f"psi={_fmt(pp.get('psi'))} fga={_fmt(seg.get('fga'))} "
           f"wgd={_fmt(seg.get('wgd'))} plots={len(found)}")
    if missing:
        msg += f" missing_plots={len(missing)}"
    if not data["pp"]:
        msg += " WARNING=no_purity_ploidy_file"
    return "OK", directory, msg


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                     argparse.RawDescriptionHelpFormatter):
    """Show defaults and keep the line breaks of the description."""


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=_HelpFormatter)
    p.add_argument("ids_file",
                   help="text file with one Isabl tumour system id per line; blank "
                        "lines and '#' comments are ignored")
    p.add_argument("outdir",
                   help="output folder; created if missing, one sub-folder per id. "
                        "Can be the same folder as the SNV plots")

    g = p.add_argument_group("Isabl lookup (read-only)")
    g.add_argument("--app-name", default="BATTENBERG",
                   help="Isabl application name to look for")
    g.add_argument("--app-version", default=None,
                   help="only use analyses of this application version, e.g. 3.0.0; "
                        "None = newest analysis of any version")

    g = p.add_argument_group("run control")
    g.add_argument("--overwrite", action="store_true",
                   help="rebuild reports that already exist (by default they are "
                        "SKIPPED). Use it to refresh an intermediate report after a "
                        "refit or force")
    g.add_argument("--dry-run", action="store_true",
                   help="only look up the analyses; writes nothing except "
                        "battenberg_summary.tsv")

    g = p.add_argument_group("output format")
    g.add_argument("--format", default="both", choices=("html", "pdf", "both"),
                   help="report file type: html, pdf, or both")
    args = p.parse_args(argv)
    args.exts = ("html", "pdf") if args.format == "both" else (args.format,)
    return args


def main(argv=None):
    args = parse_args(argv)
    args.outdir = os.path.abspath(args.outdir)

    if os.path.exists(args.outdir) and not os.path.isdir(args.outdir):
        raise SystemExit(f"ERROR: {args.outdir} exists and is not a directory")
    ids = read_ids(args.ids_file)
    os.makedirs(args.outdir, exist_ok=True)
    if not os.access(args.outdir, os.W_OK):
        raise SystemExit(f"ERROR: cannot write to {args.outdir}")

    if "pdf" in args.exts:
        import matplotlib
        matplotlib.use("Agg")  # headless (HPC nodes have no display)

    log(f"{len(ids)} id(s) -> {args.outdir}")
    rows = []
    for i, sid in enumerate(ids, 1):
        log(f"[{i}/{len(ids)}] {sid}")
        try:
            status, path, msg = run_one(sid, args)
        except SampleError as e:
            status, path, msg = "FAILED", "", str(e)
        except Exception as e:  # never let one id kill the batch
            status, path, msg = "FAILED", "", f"{type(e).__name__}: {e}"
            traceback.print_exc()
        log(f"  {sid}: {status} {msg}")
        rows.append((sid, status, path, msg))

    summary = os.path.join(args.outdir, "battenberg_summary.tsv")

    def write(tmp):
        with open(tmp, "w") as fh:
            fh.write("system_id\tstatus\tbattenberg_dir\tdetails\n")
            for r in rows:
                fh.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")
    _atomic_write(summary, write)

    n_failed = sum(r[1] == "FAILED" for r in rows)
    log(f"done: {len(rows) - n_failed} ok/skipped, {n_failed} failed. See {summary}")
    return 1 if n_failed else 0


if __name__ == "__main__":
    sys.exit(main())
