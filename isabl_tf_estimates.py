#!/usr/bin/env python3
"""
Compare the tumour fraction (purity) and ploidy estimates of Battenberg, ACE
and PURPLE for a list of Isabl tumour system ids.

For each system id in the input file, and for each tool, take the newest
analysis whose target is that id (read-only GET requests; REJECTED analyses
are ignored):

  Battenberg  app BATTENBERG
              purity, ploidy   <id>_purity_ploidy.txt (3.0.0), else the
                               FRAC_GENOME row of *_rho_and_psi.txt (1.4.0)
              plot             <id>_distance.png
  ACE         app ACE
              purity, ploidy   rho_psi.tsv once finalised, else the best
                               (first) row of ace/*_sqmodel.tsv
              plot             ace/*_bestFits.png
  PURPLE      app PURPLE (matched), else PURPLE_UNMATCHED
              purity, ploidy,  <id>.purple.purity.tsv: purity, ploidy and the
              range            minPurity/maxPurity/minPloidy/maxPloidy range
              plots            plot/<id>.circos.png (output circos) and
                               plot/<id>.purity.range.png

Each tool is tagged by the status of its analysis:
  final         SUCCEEDED (or FINISHED): the finalised solution
  intermediate  IN_PROGRESS: not finalised yet. Battenberg is read from
                tmpBattenberg/, ACE from ace/*_sqmodel.tsv, PURPLE from the
                newest purple/purple_<minPurity>_<maxPurity>/ run
Any other status, or no analysis, shows that tool as not available.

Writes:
  <outdir>/<id>/<id>.tf_estimates.html / .pdf   one report per tumour
                                                (--format html|pdf|both)
  <outdir>/tf_estimates.tsv                     all tumours, all tools,
                                                side by side

Safety:
  * Analysis files are only ever opened read-only.
  * Nothing is written outside <outdir>; ids are validated.
  * Existing reports are never overwritten unless --overwrite is given; the
    TSV is always rewritten with the current estimates.
  * A problem with one tool is shown in the report and the TSV; it doesn't
    stop the other tools or the other ids.

Examples:
  python isabl_tf_estimates.py ids.txt out_dir --dry-run    # TSV only
  python isabl_tf_estimates.py ids.txt out_dir
  python isabl_tf_estimates.py ids.txt out_dir --overwrite
"""

import argparse
import csv
import datetime
import glob
import html
import os
import sys
import traceback

from isabl_battenberg_report import (
    HTML_CSS,
    _atomic_write,
    _fmt,
    _img_tag,
    _png_bytes,
    describe,
    first_match,
    read_purity_ploidy,
)
from isabl_snv_plots import SampleError, log, read_ids

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #

FINAL = ("SUCCEEDED", "FINISHED")
INTERMEDIATE = ("IN_PROGRESS",)
TOOLS = ("Battenberg", "ACE", "PURPLE")
TSV_COLUMNS = [
    "system_id",
    "battenberg_status", "battenberg_purity", "battenberg_ploidy",
    "ace_status", "ace_purity", "ace_ploidy",
    "purple_app", "purple_status", "purple_purity", "purple_ploidy",
    "purple_min_purity", "purple_max_purity",
    "purple_min_ploidy", "purple_max_ploidy", "purple_run",
    "notes",
]


# --------------------------------------------------------------------------- #
# Isabl lookup (read-only)
# --------------------------------------------------------------------------- #


def newest_analysis(sid, app_name):
    """Newest non-REJECTED analysis of `app_name` with target `sid`, or None."""
    from isabl_cli import api  # imported lazily so --help works anywhere

    analyses = api.get_instances(
        "analyses",
        verbose=False,
        application__name=app_name,
        targets__system_id=sid,
    )
    analyses = [a for a in analyses if a["status"] != "REJECTED"]
    return max(analyses, key=lambda a: a["pk"]) if analyses else None


def stage(analysis):
    """'final', 'intermediate', or None for any other status."""
    if analysis["status"] in FINAL:
        return "final"
    if analysis["status"] in INTERMEDIATE:
        return "intermediate"
    return None


def _result(tool, analysis=None, app=None):
    return {
        "tool": tool,
        "app": app,
        "analysis": analysis,
        "stage": stage(analysis) if analysis else None,
        "dir": None,
        "purity": None,
        "ploidy": None,
        "extra": [],     # (label, value) rows shown under the tool
        "plots": [],     # (title, path or None)
        "note": "",
    }


def _unavailable(res, app_name):
    a = res["analysis"]
    if a is None:
        res["note"] = f"no {app_name} analysis"
    else:
        res["note"] = f"newest {app_name} analysis is {a['status']} ({describe(a)})"
    return res


# --------------------------------------------------------------------------- #
# Battenberg
# --------------------------------------------------------------------------- #


def battenberg(sid):
    res = _result("Battenberg", newest_analysis(sid, "BATTENBERG"), "BATTENBERG")
    if res["stage"] is None:
        return _unavailable(res, "BATTENBERG")
    storage = res["analysis"]["storage_url"]
    d = storage if res["stage"] == "final" else os.path.join(storage, "tmpBattenberg")
    res["dir"] = d
    if not os.path.isdir(d):
        raise SampleError(f"directory not found: {d}")
    pp = read_purity_ploidy(d, sid)
    if pp:
        res["purity"], res["ploidy"] = pp["purity"], pp["ploidy"]
        res["extra"].append(("source", os.path.basename(pp["source"])))
    else:
        res["note"] = "no purity/ploidy file yet"
    res["plots"].append(("Battenberg: distance (purity/ploidy fit)",
                         first_match(d, ["{sid}_distance.png", "{sid}_*distance.png"], sid)))
    return res


# --------------------------------------------------------------------------- #
# ACE
# --------------------------------------------------------------------------- #


def _second_line(path):
    with open(path) as fh:
        lines = [l for l in fh.read().splitlines() if l.strip()]
    if len(lines) < 2:
        raise SampleError(f"no data row in {path}")
    return lines[1].split("\t")


def ace(sid):
    """Same reads as the isabl_apps ACE app: rho_psi.tsv once finalised
    (columns: -, purity, ploidy), else the first row of ace/*_sqmodel.tsv
    (columns: -, ploidy, purity)."""
    res = _result("ACE", newest_analysis(sid, "ACE"), "ACE")
    if res["stage"] is None:
        return _unavailable(res, "ACE")
    d = res["dir"] = res["analysis"]["storage_url"]
    if res["stage"] == "final":
        path = os.path.join(d, "rho_psi.tsv")
        if not os.path.isfile(path):
            raise SampleError(f"ACE is finalised but {path} is missing")
        values = _second_line(path)
        res["purity"], res["ploidy"] = float(values[1]), float(values[2])
    else:
        path = first_match(os.path.join(d, "ace"), ["*_sqmodel.tsv"], sid)
        if path:
            values = _second_line(path)
            res["purity"], res["ploidy"] = float(values[2]), float(values[1])
        else:
            res["note"] = "no ace/*_sqmodel.tsv yet"
    if path:
        res["extra"].append(("source", os.path.relpath(path, d)))
    res["plots"].append(("ACE: best fits",
                         first_match(os.path.join(d, "ace"), ["*_bestFits.png"], sid)))
    return res


# --------------------------------------------------------------------------- #
# PURPLE
# --------------------------------------------------------------------------- #


def _read_purity_tsv(path):
    with open(path) as fh:
        row = next(csv.DictReader(fh, delimiter="\t"), None)
    if not row:
        raise SampleError(f"no data row in {path}")
    return row


def _float(row, key):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return None


def _same_file(a, b):
    with open(a, "rb") as fa, open(b, "rb") as fb:
        return fa.read() == fb.read()


def purple(sid):
    """PURPLE matched if the tumour has one, else PURPLE_UNMATCHED.

    Final: finalise copied the chosen purple/purple_<min>_<max>/ run to the
    top level. Intermediate: the newest run folder that has a purity.tsv.
    """
    app = "PURPLE"
    analysis = newest_analysis(sid, app)
    if analysis is None:
        app = "PURPLE_UNMATCHED"
        analysis = newest_analysis(sid, app)
    res = _result("PURPLE", analysis, app if analysis else None)
    if res["stage"] is None:
        return _unavailable(res, "PURPLE or PURPLE_UNMATCHED")

    storage = analysis["storage_url"]
    name = f"{sid}.purple.purity.tsv"
    runs = [os.path.dirname(p) for p in
            glob.glob(os.path.join(glob.escape(storage), "purple", "purple_*", name))]
    if res["stage"] == "final":
        d = storage
        if not os.path.isfile(os.path.join(d, name)):
            raise SampleError(f"PURPLE is finalised but {name} is not in {d}")
        # which run was finalised: the one whose purity.tsv was copied up
        chosen = [r for r in runs if _same_file(os.path.join(r, name), os.path.join(d, name))]
        run = os.path.basename(chosen[0]) if len(chosen) == 1 else "-"
    else:
        if not runs:
            res["note"] = f"no purple/purple_*/{name} yet"
            res["dir"] = storage
            return res
        d = max(runs, key=os.path.getmtime)
        run = os.path.basename(d)
    res["dir"] = d

    row = _read_purity_tsv(os.path.join(d, name))
    res["purity"], res["ploidy"] = _float(row, "purity"), _float(row, "ploidy")
    res["range"] = {k: _float(row, k)
                    for k in ("minPurity", "maxPurity", "minPloidy", "maxPloidy")}
    res["run"] = run
    r = res["range"]
    res["extra"] += [
        ("app", app),
        ("purity range", f"{_fmt(r['minPurity'], 2)} - {_fmt(r['maxPurity'], 2)}"),
        ("ploidy range", f"{_fmt(r['minPloidy'], 2)} - {_fmt(r['maxPloidy'], 2)}"),
        ("run", run + ("" if res["stage"] == "final" else
                       f" (newest of {len(runs)})" if len(runs) > 1 else "")),
    ]
    if row.get("status"):
        res["extra"].append(("fit status", row["status"]))
    plot_dir = os.path.join(d, "plot")
    res["plots"] += [
        ("PURPLE: output circos", first_match(plot_dir, ["{sid}.circos.png"], sid)),
        ("PURPLE: purity/ploidy range", first_match(plot_dir, ["{sid}.purity.range.png"], sid)),
    ]
    return res


# --------------------------------------------------------------------------- #
# Report
# --------------------------------------------------------------------------- #

COLORS = {"final": "#1a7f37", "intermediate": "#bf8700", None: "#6e7781"}


def run_tool(func, tool, sid):
    try:
        return func(sid)
    except SampleError as e:
        res = _result(tool)
        res["note"] = f"error: {e}"
        return res
    except Exception as e:  # one broken tool never stops the others
        traceback.print_exc()
        res = _result(tool)
        res["note"] = f"error: {type(e).__name__}: {e}"
        return res


def _status_text(res):
    if res["stage"]:
        return res["stage"]
    return "error" if res["note"].startswith("error") else "not available"


def _plots(results):
    return [p for r in results if r["stage"] for p in r["plots"]]


def write_html(path, sid, normal, results):
    e = html.escape
    out = [
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
        "<meta name='viewport' content='width=device-width,initial-scale=1'>",
        f"<title>{e(sid)}: tumour fraction estimates</title>",
        f"<style>{HTML_CSS}.na{{background:{COLORS[None]}}}"
        "th{text-align:left;padding:4px 14px 4px 0;border-bottom:2px solid #d0d7de;"
        "font-size:13px;color:#57606a}</style></head><body>",
        f"<h1>{e(sid)}: tumour fraction estimates</h1>",
        f"<p class='note'>Normal: {e(normal)}. Each tool is tagged by the status of its "
        "newest Isabl analysis: <b>final</b> = finalised solution, "
        "<b>intermediate</b> = not finalised yet.</p>",
        "<h2>Estimates</h2><table><tr><th>Tool</th><th>Status</th><th>Purity</th>"
        "<th>Ploidy</th><th>Details</th></tr>",
    ]
    for r in results:
        tag = r["stage"] or "na"
        details = "; ".join(f"{k}: {v}" for k, v in r["extra"])
        if r["note"]:
            details = (details + "; " if details else "") + r["note"]
        out.append(
            f"<tr><td><b>{e(r['tool'])}</b></td>"
            f"<td><span class='tag {tag}'>{e(_status_text(r))}</span></td>"
            f"<td>{_fmt(r['purity'])}</td><td>{_fmt(r['ploidy'])}</td>"
            f"<td>{e(details)}</td></tr>")
    out.append("</table>")

    out.append("<h2>Plots</h2>")
    for title, src in _plots(results):
        out.append(f"<h3>{e(title)}</h3>")
        out.append(_img_tag(src, title) if src else "<div class='missing'>not found</div>")

    out.append("<h2>Analyses</h2><table>")
    for r in results:
        a = r["analysis"]
        out.append(f"<tr><td>{e(r['tool'])}</td><td class='path'>"
                   f"{e(describe(a)) if a else '-'}<br>{e(r['dir'] or '')}</td></tr>")
    out.append(f"</table><p class='note'>Generated "
               f"{datetime.datetime.now():%Y-%m-%d %H:%M}.</p></body></html>\n")

    def write(tmp):
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write("\n".join(out))
    _atomic_write(path, write)


def write_pdf(path, sid, normal, results):
    """A4 landscape. Page 1: the estimates table and the Battenberg and ACE
    plots. Page 2: the PURPLE plots."""
    import io
    import textwrap

    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    a4 = (11.69, 8.27)

    def show(ax, title, src):
        ax.axis("off")
        ax.set_anchor("N")          # image (and its title) at the top of its box
        ax.set_title(title, fontsize=9, loc="left")
        if src:
            ax.imshow(plt.imread(io.BytesIO(_png_bytes(src)), format="png"))
        else:
            ax.text(0.5, 0.5, "not found", ha="center", va="center",
                    color="#cf222e", transform=ax.transAxes)

    def page(pdf, plots, header):
        fig = plt.figure(figsize=a4)
        top = 0.93
        fig.text(0.04, 0.955, f"{sid}: tumour fraction estimates", fontsize=15,
                 weight="bold")
        if header:
            fig.text(0.04, 0.925, f"Normal: {normal}", fontsize=8, color="#57606a")
            cols = (0.04, 0.16, 0.30, 0.39, 0.48)
            y = 0.89
            for x, h in zip(cols, ("Tool", "Status", "Purity", "Ploidy", "Details")):
                fig.text(x, y, h, fontsize=9, color="#57606a", weight="bold")
            for r in results:
                y -= 0.035
                details = "; ".join(f"{k}: {v}" for k, v in r["extra"])
                if r["note"]:
                    details = (details + "; " if details else "") + r["note"]
                lines = textwrap.wrap(details, 110)[:2] or [""]
                fig.text(cols[0], y, r["tool"], fontsize=10, weight="bold", va="top")
                fig.text(cols[1], y, _status_text(r), fontsize=10, va="top",
                         color=COLORS[r["stage"]], weight="bold")
                fig.text(cols[2], y, _fmt(r["purity"]), fontsize=10, va="top")
                fig.text(cols[3], y, _fmt(r["ploidy"]), fontsize=10, va="top")
                fig.text(cols[4], y, "\n".join(lines), fontsize=7.5, va="top")
                y -= 0.012 * (len(lines) - 1)
            top = y - 0.04
        if plots:
            n = len(plots)
            width = 0.92 / n
            for i, (title, src) in enumerate(plots):
                show(fig.add_axes((0.04 + i * width, 0.04, width - 0.02, top - 0.07)),
                     title, src)
        pdf.savefig(fig)
        plt.close(fig)

    by_tool = {r["tool"]: [p for p in r["plots"]] if r["stage"] else [] for r in results}

    def write(tmp):
        with PdfPages(tmp) as pdf:
            page(pdf, by_tool["Battenberg"] + by_tool["ACE"], header=True)
            if by_tool["PURPLE"]:
                page(pdf, by_tool["PURPLE"], header=False)
    _atomic_write(path, write)


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #


def tsv_row(sid, results):
    bb, ac, pu = (results[i] for i in range(3))
    rng = pu.get("range") or {}
    notes = "; ".join(f"{r['tool']}: {r['note']}" for r in results if r["note"])
    return [
        sid,
        _status_text(bb), _fmt(bb["purity"]), _fmt(bb["ploidy"]),
        _status_text(ac), _fmt(ac["purity"]), _fmt(ac["ploidy"]),
        pu["app"] or "-", _status_text(pu), _fmt(pu["purity"]), _fmt(pu["ploidy"]),
        _fmt(rng.get("minPurity")), _fmt(rng.get("maxPurity")),
        _fmt(rng.get("minPloidy")), _fmt(rng.get("maxPloidy")),
        pu.get("run") or "-",
        notes or "-",
    ]


def run_one(sid, args):
    sample_dir = os.path.join(args.outdir, sid)
    if os.path.dirname(os.path.realpath(sample_dir)) != os.path.realpath(args.outdir):
        raise SampleError(f"refusing to write outside {args.outdir}")

    results = [run_tool(battenberg, "Battenberg", sid),
               run_tool(ace, "ACE", sid),
               run_tool(purple, "PURPLE", sid)]
    for r in results:
        log(f"  {sid}: {r['tool']}: {_status_text(r)} purity={_fmt(r['purity'])} "
            f"ploidy={_fmt(r['ploidy'])} {r['note']}")

    status = "OK"
    if not any(r["stage"] for r in results):
        status = "NO_DATA"
    elif args.dry_run:
        status = "DRY_RUN"
    else:
        base = os.path.join(sample_dir, f"{sid}.tf_estimates")
        outputs = [f"{base}.{e}" for e in args.exts]
        if not args.overwrite and all(os.path.exists(p) for p in outputs):
            status = "SKIPPED"
        else:
            os.makedirs(sample_dir, exist_ok=True)
            normal = "-"
            for r in results:
                refs = (r["analysis"] or {}).get("references") or []
                if refs:
                    normal = ",".join(x["system_id"] for x in refs)
                    break
            if "html" in args.exts:
                write_html(f"{base}.html", sid, normal, results)
            if "pdf" in args.exts:
                write_pdf(f"{base}.pdf", sid, normal, results)
    return status, tsv_row(sid, results)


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
                        "Can be the same folder as the other reports")
    g = p.add_argument_group("run control")
    g.add_argument("--overwrite", action="store_true",
                   help="rebuild reports that already exist (by default they are "
                        "SKIPPED; the TSV is always rewritten)")
    g.add_argument("--dry-run", action="store_true",
                   help="read the estimates and write only tf_estimates.tsv, no reports")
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

    import matplotlib
    matplotlib.use("Agg")  # headless (HPC nodes have no display)

    log(f"{len(ids)} id(s) -> {args.outdir}")
    rows, failed = [], 0
    for i, sid in enumerate(ids, 1):
        log(f"[{i}/{len(ids)}] {sid}")
        try:
            status, row = run_one(sid, args)
        except Exception as e:  # never let one id kill the batch
            traceback.print_exc()
            status = "FAILED"
            row = [sid] + ["-"] * (len(TSV_COLUMNS) - 2) + [f"{type(e).__name__}: {e}"]
            failed += 1
        log(f"  {sid}: {status}")
        rows.append([row[0], status] + row[1:])

    summary = os.path.join(args.outdir, "tf_estimates.tsv")

    def write(tmp):
        with open(tmp, "w") as fh:
            fh.write("\t".join(["system_id", "report"] + TSV_COLUMNS[1:]) + "\n")
            for r in rows:
                fh.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")
    _atomic_write(summary, write)

    log(f"done: {len(rows) - failed} ok, {failed} failed. See {summary}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
