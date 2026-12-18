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
    res["fit_status"] = row.get("status") or None
    res["extra"] += [
        ("app", app),
        ("run", run + ("" if res["stage"] == "final" else
                       f" (newest of {len(runs)})" if len(runs) > 1 else "")),
    ]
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


def _titled(res, title, sep="   "):
    """Plot title with the tool's estimate, e.g. 'ACE: best fits  (purity 0.90, ploidy 2.00)'."""
    return f"{title}{sep}(purity {_fmt(res['purity'], 2)}, ploidy {_fmt(res['ploidy'], 2)})"


def _plots(results):
    return [(_titled(r, t), src) for r in results if r["stage"] for t, src in r["plots"]]


def _range(res, lo, hi):
    rng = res.get("range") or {}
    if rng.get(lo) is None or rng.get(hi) is None:
        return "-"
    return f"{rng[lo]:.2f} - {rng[hi]:.2f}"


def _warning(res):
    """A fit status worth flagging (PURPLE: anything but NORMAL), else ''."""
    fs = res.get("fit_status")
    return f"fit status {fs}" if fs and fs != "NORMAL" else ""


def table_rows(results):
    """(tool, status, stage, purity, ploidy, purity range, ploidy range,
    notes, warning) per tool."""
    rows = []
    for r in results:
        notes = "; ".join(f"{k}: {v}" for k, v in r["extra"])
        if r["note"]:
            notes = (notes + "; " if notes else "") + r["note"]
        rows.append((r["tool"], _status_text(r), r["stage"], _fmt(r["purity"]),
                     _fmt(r["ploidy"]), _range(r, "minPurity", "maxPurity"),
                     _range(r, "minPloidy", "maxPloidy"), notes, _warning(r)))
    return rows


def draw_comparison(ax_purity, ax_ploidy, results):
    """One row per tool: a dot at the estimate (coloured by status) and, for
    PURPLE, a bar over its purity/ploidy range."""
    tools = [r["tool"] for r in results]
    ys = list(range(len(results)))[::-1]
    ploidies = [r["ploidy"] for r in results if r["ploidy"] is not None]
    ranges = [(r.get("range") or {}).get("maxPloidy") for r in results]
    top = max([5.0] + [p + 0.5 for p in ploidies] + [x + 0.3 for x in ranges if x])
    for ax, key, lo, hi, xlim, label in (
            (ax_purity, "purity", "minPurity", "maxPurity", (0, 1.05), "Purity"),
            (ax_ploidy, "ploidy", "minPloidy", "maxPloidy", (0, top), "Ploidy")):
        for y, r in zip(ys, results):
            rng = r.get("range") or {}
            if rng.get(lo) is not None and rng.get(hi) is not None:
                ax.plot([rng[lo], rng[hi]], [y, y], color=COLORS[r["stage"]],
                        alpha=0.3, linewidth=7, solid_capstyle="round", zorder=1)
            v = r[key]
            if v is None:
                ax.text(xlim[0] + 0.01 * xlim[1], y, "n/a", va="center",
                        fontsize=8, color=COLORS[None])
                continue
            ax.scatter([v], [y], s=60, color=COLORS[r["stage"]], zorder=3,
                       edgecolor="white", linewidth=0.8)
            ax.annotate(f"{v:.2f}", (v, y), xytext=(0, 7), textcoords="offset points",
                        ha="center", fontsize=8)
        ax.set_xlim(*xlim)
        ax.set_ylim(-0.6, len(results) - 0.3)
        ax.set_yticks(ys)
        ax.set_yticklabels(tools, fontsize=9)
        ax.set_xlabel(label, fontsize=9)
        ax.tick_params(axis="x", labelsize=8)
        ax.grid(axis="x", color="#e5e5e5", linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="y", length=0)
    ax_ploidy.set_yticklabels([])
    if any(r.get("range") for r in results):
        ax_purity.set_title("dot = estimate, bar = PURPLE range; green = final, "
                            "amber = intermediate", loc="left", fontsize=7.5,
                            color="#57606a")


def comparison_png(results):
    import io

    import matplotlib.pyplot as plt

    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 1.9))
    draw_comparison(a, b, results)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


REPORT_CSS = (
    f"{HTML_CSS}.na{{background:{COLORS[None]}}}"
    "th{text-align:left;padding:4px 14px 4px 0;border-bottom:2px solid #d0d7de;"
    "font-size:13px;color:#57606a}.warn{color:#cf222e;font-weight:600}"
    ".num{font-variant-numeric:tabular-nums}"
)
STATUS_NOTE = ("Each tool is tagged by the status of its newest Isabl analysis: "
               "<b>final</b> = finalised solution, <b>intermediate</b> = not "
               "finalised yet.")


def html_head(title):
    return [
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
        "<meta name='viewport' content='width=device-width,initial-scale=1'>",
        f"<title>{html.escape(title)}</title>",
        f"<style>{REPORT_CSS}</style></head><body>",
        f"<h1>{html.escape(title)}</h1>",
    ]


def html_estimates(results):
    """The estimates table and the comparison strip."""
    e = html.escape
    out = ["<table><tr><th>Tool</th><th>Status</th><th>Purity</th>"
           "<th>Ploidy</th><th>Purity range</th><th>Ploidy range</th><th>Notes</th></tr>"]
    for tool, status, stage, pur, plo, prng, plrng, notes, warn in table_rows(results):
        tag = stage or "na"
        out.append(
            f"<tr><td><b>{e(tool)}</b></td>"
            f"<td><span class='tag {tag}'>{e(status)}</span></td>"
            f"<td class='num'>{pur}</td><td class='num'>{plo}</td>"
            f"<td class='num'>{prng}</td><td class='num'>{plrng}</td>"
            f"<td>{f'<span class=warn>{e(warn)}</span><br>' if warn else ''}"
            f"<span class='note'>{e(notes)}</span></td></tr>")
    out.append("</table>")
    out.append(_img_tag(comparison_png(results), "comparison"))
    return out


def html_tool_plots(results):
    """Every tool's plots, one <h3> each."""
    out = []
    for title, src in _plots(results):
        out.append(f"<h3>{html.escape(title)}</h3>")
        out.append(_img_tag(src, title) if src else "<div class='missing'>not found</div>")
    return out


def html_analysis_rows(results):
    """<tr> rows: tool, analysis, folder."""
    e = html.escape
    return [f"<tr><td>{e(r['tool'])}</td><td class='path'>"
            f"{e(describe(r['analysis'])) if r['analysis'] else '-'}<br>"
            f"{e(r['dir'] or '')}</td></tr>" for r in results]


def html_footer():
    return (f"<p class='note'>Generated {datetime.datetime.now():%Y-%m-%d %H:%M}."
            "</p></body></html>\n")


def write_text(path, lines):
    def write(tmp):
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines))
    _atomic_write(path, write)


def write_html(path, sid, normal, results):
    out = html_head(f"{sid}: tumour fraction estimates")
    out.append(f"<p class='note'>Normal: {html.escape(normal)}. {STATUS_NOTE}</p>")
    out.append("<h2>Estimates</h2>")
    out += html_estimates(results)
    out.append("<h2>Plots</h2>")
    out += html_tool_plots(results)
    out.append("<h2>Analyses</h2><table>")
    out += html_analysis_rows(results)
    out.append("</table>")
    out.append(html_footer())
    write_text(path, out)


# PDF building blocks (also used by isabl_tf_assessment.py)

A4 = (11.69, 8.27)       # landscape, inches


def pdf_show(ax, title, src):
    """A PNG (path or bytes) in `ax`, anchored top-left under its title."""
    import io

    import matplotlib.pyplot as plt

    ax.axis("off")
    ax.set_anchor("NW")         # image top-left, so its title sits right above it
    ax.set_title(title, fontsize=9, loc="left")
    if src:
        # interpolation="none": the PDF keeps the PNG's own pixels instead of
        # resampling it down to the figure's 100 dpi
        ax.imshow(plt.imread(io.BytesIO(_png_bytes(src)), format="png"),
                  interpolation="none")
    else:
        ax.text(0.5, 0.5, "not found", ha="center", va="center",
                color="#cf222e", transform=ax.transAxes)


def pdf_header(fig, title, normal):
    fig.text(0.04, 0.955, title, fontsize=15, weight="bold")
    fig.text(0.04, 0.927, f"Normal: {normal}   |   generated "
             f"{datetime.datetime.now():%Y-%m-%d %H:%M}", fontsize=8,
             color="#57606a")


def tool_plots(results, tool, sep="   "):
    """(title with the estimate, source) of one tool's plots; [] if unavailable."""
    r = next(r for r in results if r["tool"] == tool)
    return [(_titled(r, t, sep), src) for t, src in r["plots"]] if r["stage"] else []


def pdf_estimates(fig, results, top=0.885):
    """Draw the estimates table and the comparison strip from `top` down;
    return the y of the bottom of the strip."""
    import textwrap

    import matplotlib.pyplot as plt

    cols = (0.04, 0.135, 0.245, 0.305, 0.365, 0.46, 0.555)
    heads = ("Tool", "Status", "Purity", "Ploidy", "Purity range",
             "Ploidy range", "Notes")
    y = top
    for x, h in zip(cols, heads):
        fig.text(x, y, h, fontsize=8.5, color="#57606a", weight="bold")
    fig.add_artist(plt.Line2D([0.04, 0.96], [y - 0.008] * 2, color="#d0d7de",
                              linewidth=1.2))
    for tool, status, stage, pur, plo, prng, plrng, notes, warn in table_rows(results):
        y -= 0.036
        fig.text(cols[0], y, tool, fontsize=10, weight="bold", va="top")
        fig.text(cols[1], y, status, fontsize=10, va="top", weight="bold",
                 color=COLORS[stage])
        for x, v in zip(cols[2:6], (pur, plo, prng, plrng)):
            fig.text(x, y, v, fontsize=10, va="top")
        lines = ([warn] if warn else []) + textwrap.wrap(notes, 75)[:2]
        for i, line in enumerate(lines):
            fig.text(cols[6], y - 0.017 * i, line, va="top",
                     fontsize=8 if i or not warn else 8.5,
                     color="#cf222e" if warn and i == 0 else "#1f2328",
                     weight="bold" if warn and i == 0 else "normal")
        y -= 0.017 * max(len(lines) - 1, 0)
    fig.add_artist(plt.Line2D([0.04, 0.96], [y - 0.022] * 2, color="#eaeef2",
                              linewidth=1))

    # comparison strip under the table
    strip_top = y - 0.05
    h = 0.15
    draw_comparison(fig.add_axes((0.11, strip_top - h, 0.36, h)),
                    fig.add_axes((0.56, strip_top - h, 0.36, h)), results)
    return strip_top - h


def pdf_cn_page(pdf, header, results):
    """The PURPLE output circos large on the left at full height; the
    Battenberg distance and PURPLE range plots stacked on the right. Without
    a circos, the others sit side by side. No page if there are no plots."""
    import matplotlib.pyplot as plt

    purple_plots = tool_plots(results, "PURPLE", "\n")      # [circos, range]
    big = purple_plots[0] if purple_plots else None
    small = tool_plots(results, "Battenberg", "\n") + purple_plots[1:]
    if not (big or small):
        return
    fig = plt.figure(figsize=A4)
    header(fig)
    if big:
        pdf_show(fig.add_axes((0.04, 0.03, 0.56, 0.83)), *big)
        boxes = [(0.63, 0.47, 0.34, 0.39), (0.63, 0.03, 0.34, 0.39)]
    else:
        boxes = [(0.04, 0.03, 0.45, 0.83), (0.51, 0.03, 0.45, 0.83)]
    for box, (title, src) in zip(boxes, small):
        pdf_show(fig.add_axes(box), title, src)
    pdf.savefig(fig)
    plt.close(fig)


def write_pdf(path, sid, normal, results):
    """A4 landscape, 2 pages.
    Page 1: estimates table, comparison strip, ACE best fits (full width).
    Page 2: Battenberg distance, PURPLE circos, PURPLE purity/ploidy range."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    def header(fig):
        pdf_header(fig, f"{sid}: tumour fraction estimates", normal)

    def page1(pdf):
        fig = plt.figure(figsize=A4)
        header(fig)
        bottom = pdf_estimates(fig, results)
        ace = tool_plots(results, "ACE")
        if ace:
            pdf_show(fig.add_axes((0.04, 0.03, 0.92, bottom - 0.12)), *ace[0])
        pdf.savefig(fig)
        plt.close(fig)

    def write(tmp):
        with PdfPages(tmp) as pdf:
            page1(pdf)
            pdf_cn_page(pdf, header, results)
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


def collect(sid):
    """Battenberg, ACE and PURPLE results for one id, in that order."""
    results = [run_tool(battenberg, "Battenberg", sid),
               run_tool(ace, "ACE", sid),
               run_tool(purple, "PURPLE", sid)]
    for r in results:
        log(f"  {sid}: {r['tool']}: {_status_text(r)} purity={_fmt(r['purity'])} "
            f"ploidy={_fmt(r['ploidy'])} {r['note']}")
    return results


def normal_of(results):
    """The normal(s) of the first tool whose analysis has references, else '-'."""
    for r in results:
        refs = (r["analysis"] or {}).get("references") or []
        if refs:
            return ",".join(x["system_id"] for x in refs)
    return "-"


def run_one(sid, args):
    sample_dir = os.path.join(args.outdir, sid)
    if os.path.dirname(os.path.realpath(sample_dir)) != os.path.realpath(args.outdir):
        raise SampleError(f"refusing to write outside {args.outdir}")

    results = collect(sid)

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
            normal = normal_of(results)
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
