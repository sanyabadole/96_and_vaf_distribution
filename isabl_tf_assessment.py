#!/usr/bin/env python3
"""
One complete tumour fraction (TF) assessment report per Isabl tumour system
id: everything in the TF estimates report (isabl_tf_estimates.py) plus the
SNV evidence from ANNOT_SNVS (isabl_snv_plots.py), side by side.

For each system id in the input file (read-only GET requests):

  Tumour fraction  Battenberg, ACE and PURPLE purity and ploidy, final or
                   intermediate, with the comparison strip and each tool's
                   plots, exactly as in isabl_tf_estimates.py, plus the
                   Battenberg genome-wide copy-number plot (as in
                   isabl_battenberg_report.py) below the ACE best fits
  SNVs             the SUCCEEDED ANNOT_SNVS analysis, read exactly as in
                   isabl_snv_plots.py, split into
                     unfiltered  every SNV in the annotated TSV
                     filtered    NUMBER_OF_CALLERS = 3, or = 2 with
                                 FLAGS_ALL = PASS
                   and drawn as
                     VAF distribution (unfiltered and filtered)
                     SBS96 profile    (unfiltered and filtered)

Each VAF plot also marks purity / 2 for every tool that has a purity: the VAF
of a clonal heterozygous SNV in a copy-neutral diploid region. If a tool's
purity is right, the clonal VAF peak should sit near its line
(--no-expected-vaf turns the lines off). The SNV table lists each VAF peak and
twice its value, the purity that peak implies under the same assumption.

Writes:
  <outdir>/<id>/<id>.tf_assessment.html / .pdf   one report per tumour
                                                 (--format html|pdf|both)
  <outdir>/tf_assessment.tsv                     one row per id: TF estimates
                                                 of all tools + SNV summary

The SNV plots are embedded in the report; no separate PNGs are written (use
isabl_snv_plots.py for those).

Safety:
  * Analysis files are only ever opened read-only.
  * Nothing is written outside <outdir>; ids are validated.
  * Existing reports are never overwritten unless --overwrite is given. The
    TSV is always rewritten; for SKIPPED and DRY_RUN ids the SNV TSV is only
    looked up, not read, so their SNV counts are '-'.
  * A problem with one tool or with the SNVs is shown in the report and the
    TSV; it doesn't stop the rest of the report or the other ids.

Examples:
  python isabl_tf_assessment.py ids.txt out_dir --dry-run    # TSV only
  python isabl_tf_assessment.py ids.txt out_dir
  python isabl_tf_assessment.py ids.txt out_dir --overwrite
"""

import argparse
import html
import io
import os
import sys
import traceback

from isabl_battenberg_report import (
    GENOMEWIDE_TITLE,
    _atomic_write,
    _fmt,
    _img_tag,
    describe,
    first_match,
    plot_genomewide,
    subclone_stats,
)
from isabl_snv_plots import (
    FILTER_RULE,
    SET_COLORS,
    SETS,
    SampleError,
    add_lookup_args,
    add_vaf_args,
    draw_sbs96,
    draw_vaf,
    find_analysis,
    find_tsv,
    log,
    process_tsv,
    read_ids,
    set_labels,
    vaf_caption,
)
from isabl_tf_estimates import (
    A4,
    STATUS_NOTE,
    TSV_COLUMNS as TF_COLUMNS,
    _titled,
    collect,
    html_analysis_rows,
    html_estimates,
    html_footer,
    html_head,
    normal_of,
    pdf_cn_page,
    pdf_estimates,
    pdf_header,
    pdf_show,
    tool_plots,
    tsv_row as tf_tsv_row,
    write_text,
)

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #

TOOL_COLORS = {"Battenberg": "#0550ae", "ACE": "#e16f24", "PURPLE": "#8250df"}
SNV_COLUMNS = [
    "annot_snvs_pk", "snv_tsv",
    "snvs_unfiltered", "snvs_filtered",
    "vaf_median_unfiltered", "vaf_median_filtered",
    "vaf_peaks_unfiltered", "vaf_peaks_filtered",
]
# TF columns without their trailing 'notes', the SNV columns, one shared 'notes'
TSV_COLUMNS = TF_COLUMNS[:-1] + SNV_COLUMNS + ["notes"]
EXPECTED_NOTE = ("Dash-dot lines on the VAF plots: purity / 2 of each tool, the VAF "
                 "of a clonal heterozygous SNV in a copy-neutral diploid region. "
                 "'2 x peak' is the purity a VAF peak implies under the same "
                 "assumption; copy-number gains, LOH and subclonal SNVs move peaks "
                 "away from it.")


# --------------------------------------------------------------------------- #
# SNVs
# --------------------------------------------------------------------------- #


def _png(fig, dpi):
    import matplotlib.pyplot as plt

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


def expected_vaf_markers(results):
    """(purity / 2, label, colour) for each tool that has a purity."""
    return [(r["purity"] / 2, f"{r['tool']}: purity/2 = {r['purity'] / 2:.2f}",
             TOOL_COLORS.get(r["tool"], "#555555"))
            for r in results if r["purity"] is not None]


def _snv_result():
    return {
        "analysis": None,
        "tsv": None,
        "n": {},            # set -> number of SNVs
        "with_vaf": {},     # set -> number of SNVs with a VAF
        "median": {},       # set -> median VAF or None
        "peaks": {},        # set -> [peak VAF, ...]
        "plots": {},        # 'vaf_<set>' / 'sbs96_<set>' -> PNG bytes
        "absent": [],       # callers never seen in CALLED_BY
        "note": "",
    }


def snvs(sid, args, results, parse=True):
    """Look up ANNOT_SNVS and, if `parse`, read the TSV and draw the plots.
    Never raises: a problem is put in the result's 'note'."""
    import numpy as np

    res = _snv_result()
    try:
        res["analysis"] = find_analysis(sid, args.app_name, args.app_version,
                                        args.pick_latest)
        res["tsv"] = find_tsv(sid, res["analysis"]["storage_url"])
        log(f"  {sid}: SNVs: analysis pk {res['analysis']['pk']} -> {res['tsv']}")
        if not parse:
            return res
        data = process_tsv(res["tsv"], args)
        labels, res["absent"] = set_labels(res["tsv"], data)
        markers = [] if args.no_expected_vaf else expected_vaf_markers(results)
        for k in SETS:
            title, subtitle = labels[k]
            vafs = data["vafs"][k]
            res["n"][k] = data["n"][k]
            res["with_vaf"][k] = len(vafs)
            res["median"][k] = float(np.median(vafs)) if vafs else None
            fig, res["peaks"][k] = draw_vaf(sid, vafs, title, subtitle,
                                            vaf_caption(data, k, args), args,
                                            SET_COLORS[k], markers)
            res["plots"][f"vaf_{k}"] = _png(fig, args.dpi)
            res["plots"][f"sbs96_{k}"] = _png(
                draw_sbs96(sid, data["counts"][k], title, subtitle), args.dpi)
    except SampleError as e:
        res["note"] = f"error: {e}"
    except Exception as e:  # a broken SNV section never stops the TF part
        traceback.print_exc()
        res["note"] = f"error: {type(e).__name__}: {e}"
    if res["note"]:
        log(f"  {sid}: SNVs: {res['note']}")
    return res


def _peaks(peaks, double=False):
    if not peaks:
        return "-"
    return ", ".join(f"{min(2 * p, 1.0) if double else p:.2f}" for p in peaks)


def snv_rows(snv):
    """(set, SNVs, with VAF, median VAF, peaks, 2 x peaks) per set."""
    rows = []
    for k in SETS:
        if k not in snv["n"]:
            continue
        rows.append((k, f"{snv['n'][k]:,}", f"{snv['with_vaf'][k]:,}",
                     _fmt(snv["median"][k], 2), _peaks(snv["peaks"][k]),
                     _peaks(snv["peaks"][k], double=True)))
    return rows


def snv_warning(snv):
    if snv["absent"]:
        return (f"no {'/'.join(snv['absent'])} calls in this file: the filtered set "
                "is only '2 callers and PASS'")
    return ""


def snv_source(snv):
    if not snv["analysis"]:
        return "-"
    return f"ANNOT_SNVS {describe(snv['analysis'])}"


# --------------------------------------------------------------------------- #
# Battenberg genome-wide copy number
# --------------------------------------------------------------------------- #


def genomewide(sid, results):
    """(title, PNG bytes or None) of the genome-wide copy-number plot that
    isabl_battenberg_report.py draws from <sid>_subclones.txt, read from the
    same folder as the Battenberg estimate. None if Battenberg is unavailable."""
    bb = next(r for r in results if r["tool"] == "Battenberg")
    if not bb["stage"] or not bb["dir"]:
        return None
    title = _titled(bb, f"Battenberg: {GENOMEWIDE_TITLE[0].lower()}{GENOMEWIDE_TITLE[1:]}")
    try:
        sub = first_match(bb["dir"], ["{sid}_subclones.txt"], sid)
        seg = subclone_stats(sub) if sub else None
        if not seg or not seg["segs"]:
            log(f"  {sid}: Battenberg: no usable {sid}_subclones.txt in {bb['dir']}")
            return title, None
        pp = {"purity": bb["purity"], "ploidy": bb["ploidy"]}
        return title, plot_genomewide(sid, seg["segs"], pp)
    except Exception as e:  # a missing plot never stops the report
        log(f"  {sid}: Battenberg: genome-wide plot failed: {type(e).__name__}: {e}")
        return title, None


def report_plots(results, gw):
    """Each tool's plots in tool order, with the genome-wide copy-number plot
    right after the ACE best fits."""
    plots = []
    for r in results:
        if r["stage"]:
            plots += [(_titled(r, t), src) for t, src in r["plots"]]
        if r["tool"] == "ACE" and gw:
            plots.append(gw)
    return plots


# --------------------------------------------------------------------------- #
# Report
# --------------------------------------------------------------------------- #


def write_html(path, sid, normal, results, snv, gw, args):
    e = html.escape
    out = html_head(f"{sid}: tumour fraction assessment")
    out.append(f"<p class='note'>Normal: {e(normal)}. {STATUS_NOTE}</p>")

    out.append("<h2>Tumour fraction estimates</h2>")
    out += html_estimates(results)

    out.append("<h2>SNVs</h2>")
    if snv["note"]:
        out.append(f"<p class='missing'>{e(snv['note'])}</p>")
    if snv["tsv"]:
        out.append(f"<p class='note'>{e(snv_source(snv))}<br>"
                   f"<span class='path'>{e(snv['tsv'])}</span><br>"
                   f"Filtered = {e(FILTER_RULE)}. VAF column: {e(args.vaf_column)}.</p>")
    if snv_warning(snv):
        out.append(f"<p class='warn'>{e(snv_warning(snv))}</p>")
    rows = snv_rows(snv)
    if rows:
        out.append("<table><tr><th>Set</th><th>SNVs</th><th>With VAF</th>"
                   "<th>Median VAF</th><th>VAF peaks</th><th>2 x peak</th></tr>")
        for row in rows:
            out.append("<tr><td><b>" + e(row[0]) + "</b></td>"
                       + "".join(f"<td class='num'>{e(v)}</td>" for v in row[1:])
                       + "</tr>")
        out.append("</table>")
        if not args.no_expected_vaf:
            out.append(f"<p class='note'>{e(EXPECTED_NOTE)}</p>")
    if snv["plots"]:
        out.append("<h3>VAF distribution</h3><div class='grid'>")
        for k in SETS:
            out.append(f"<div>{_img_tag(snv['plots'][f'vaf_{k}'], f'VAF {k}')}</div>")
        out.append("</div><h3>SBS96 profile</h3>")
        for k in SETS:
            out.append(_img_tag(snv["plots"][f"sbs96_{k}"], f"SBS96 {k}"))

    out.append("<h2>Tumour fraction plots</h2>")
    for title, src in report_plots(results, gw):
        out.append(f"<h3>{e(title)}</h3>")
        out.append(_img_tag(src, title) if src else "<div class='missing'>not found</div>")

    out.append("<h2>Analyses</h2><table>")
    out += html_analysis_rows(results)
    out.append(f"<tr><td>SNVs</td><td class='path'>{e(snv_source(snv))}<br>"
               f"{e(snv['tsv'] or '')}</td></tr></table>")
    out.append(html_footer())
    write_text(path, out)


def write_pdf(path, sid, normal, results, snv, gw, args):
    """A4 landscape.
    Page 1: TF estimates table, comparison strip, VAF unfiltered | filtered.
    Page 2: SNV table, SBS96 unfiltered and filtered.
    Page 3: ACE best fits, Battenberg genome-wide copy number below it
            (whichever are available).
    Page 4: PURPLE circos, Battenberg distance, PURPLE purity/ploidy range."""
    import textwrap

    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    def header(fig):
        pdf_header(fig, f"{sid}: tumour fraction assessment", normal)

    def message(fig, y, text, color="#cf222e"):
        fig.text(0.04, y, text, fontsize=9, color=color, va="top")

    def page1(pdf):
        fig = plt.figure(figsize=A4)
        header(fig)
        bottom = pdf_estimates(fig, results)
        if snv["plots"]:
            h = bottom - 0.12      # leaves room for the strip's x-axis label
            for x, k in zip((0.04, 0.51), SETS):
                pdf_show(fig.add_axes((x, 0.03, 0.45, h)), f"VAF distribution: {k}",
                         snv["plots"][f"vaf_{k}"])
        else:
            message(fig, bottom - 0.06, f"SNVs: {snv['note'] or 'not read'}")
        pdf.savefig(fig)
        plt.close(fig)

    def page2(pdf):
        fig = plt.figure(figsize=A4)
        header(fig)
        y = 0.885
        message(fig, y, f"{snv_source(snv)}   |   filtered = {FILTER_RULE}   |   "
                f"VAF column: {args.vaf_column}", color="#57606a")
        if snv_warning(snv):
            y -= 0.025
            message(fig, y, snv_warning(snv))
        y -= 0.04
        cols = (0.04, 0.14, 0.24, 0.34, 0.45, 0.70)
        heads = ("Set", "SNVs", "With VAF", "Median VAF", "VAF peaks", "2 x peak")
        for x, h in zip(cols, heads):
            fig.text(x, y, h, fontsize=8.5, color="#57606a", weight="bold")
        fig.add_artist(plt.Line2D([0.04, 0.96], [y - 0.008] * 2, color="#d0d7de",
                                  linewidth=1.2))
        for row in snv_rows(snv):
            y -= 0.032
            for i, (x, v) in enumerate(zip(cols, row)):
                fig.text(x, y, v, fontsize=10, va="top",
                         weight="bold" if i == 0 else "normal")
        y -= 0.045
        if not args.no_expected_vaf:
            lines = textwrap.wrap(EXPECTED_NOTE, 170)
            message(fig, y, "\n".join(lines), color="#57606a")
            y -= 0.022 * len(lines) + 0.03
        h = (y - 0.03 - 0.05) / 2
        for i, k in enumerate(SETS):
            top = y - i * (h + 0.05)
            pdf_show(fig.add_axes((0.04, top - h, 0.92, h)), f"SBS96 profile: {k}",
                     snv["plots"][f"sbs96_{k}"])
        pdf.savefig(fig)
        plt.close(fig)

    def page_ace_cn(pdf):
        ace = tool_plots(results, "ACE")
        if not (ace or gw):
            return
        fig = plt.figure(figsize=A4)
        header(fig)
        if ace and gw:
            pdf_show(fig.add_axes((0.04, 0.42, 0.92, 0.44)), *ace[0])
            pdf_show(fig.add_axes((0.04, 0.03, 0.92, 0.33)), *gw)
        elif ace:
            pdf_show(fig.add_axes((0.04, 0.03, 0.92, 0.83)), *ace[0])
        else:
            pdf_show(fig.add_axes((0.04, 0.50, 0.92, 0.36)), *gw)
        pdf.savefig(fig)
        plt.close(fig)

    def write(tmp):
        with PdfPages(tmp) as pdf:
            page1(pdf)
            if snv["plots"]:
                page2(pdf)
            page_ace_cn(pdf)
            pdf_cn_page(pdf, header, results)
    _atomic_write(path, write)


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #


def tsv_row(sid, results, snv):
    tf = tf_tsv_row(sid, results)
    a = snv["analysis"]

    def per_set(key, fmt):
        return [fmt(snv[key][k]) if k in snv[key] else "-" for k in SETS]

    notes = [n for n in (tf[-1] if tf[-1] != "-" else "",
                         f"SNVs: {snv['note']}" if snv["note"] else "",
                         f"SNVs: WARNING {snv_warning(snv)}" if snv_warning(snv) else "")
             if n]
    return (tf[:-1]
            + [a["pk"] if a else "-", snv["tsv"] or "-"]
            + per_set("n", str)
            + per_set("median", lambda v: _fmt(v))
            + per_set("peaks", lambda v: ",".join(map(str, v)) or "-")
            + ["; ".join(notes) or "-"])


def run_one(sid, args):
    sample_dir = os.path.join(args.outdir, sid)
    if os.path.dirname(os.path.realpath(sample_dir)) != os.path.realpath(args.outdir):
        raise SampleError(f"refusing to write outside {args.outdir}")

    results = collect(sid)
    base = os.path.join(sample_dir, f"{sid}.tf_assessment")
    outputs = [f"{base}.{e}" for e in args.exts]
    if args.dry_run:
        status = "DRY_RUN"
    elif not args.overwrite and all(os.path.exists(p) for p in outputs):
        status = "SKIPPED"
    else:
        status = "OK"
    snv = snvs(sid, args, results, parse=status == "OK")

    has_snvs = bool(snv["tsv"]) and not snv["note"]
    if not any(r["stage"] for r in results) and not has_snvs:
        status = "NO_DATA"
    elif status == "OK":
        os.makedirs(sample_dir, exist_ok=True)
        normal = normal_of(results)
        if normal == "-" and snv["analysis"]:
            normal = ",".join(x["system_id"]
                              for x in snv["analysis"].get("references") or []) or "-"
        gw = genomewide(sid, results)
        if "html" in args.exts:
            write_html(f"{base}.html", sid, normal, results, snv, gw, args)
        if "pdf" in args.exts:
            write_pdf(f"{base}.pdf", sid, normal, results, snv, gw, args)
    return status, tsv_row(sid, results, snv)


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
    add_vaf_args(p).add_argument(
        "--no-expected-vaf", action="store_true",
        help="don't draw each tool's purity / 2 on the VAF plots")
    add_lookup_args(p, "SNV lookup (read-only; Battenberg, ACE and PURPLE always "
                       "use their newest analysis)")
    g = p.add_argument_group("run control")
    g.add_argument("--overwrite", action="store_true",
                   help="rebuild reports that already exist (by default they are "
                        "SKIPPED; the TSV is always rewritten)")
    g.add_argument("--dry-run", action="store_true",
                   help="look up the estimates and the SNV TSVs and write only "
                        "tf_assessment.tsv, no reports")
    g = p.add_argument_group("output format")
    g.add_argument("--format", default="both", choices=("html", "pdf", "both"),
                   help="report file type: html, pdf, or both")
    g.add_argument("--dpi", type=int, default=150,
                   help="resolution of the SNV plots embedded in the report")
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

    summary = os.path.join(args.outdir, "tf_assessment.tsv")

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
