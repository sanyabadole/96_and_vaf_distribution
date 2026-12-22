#!/usr/bin/env python3
"""
Make SBS96 (COSMIC-style trinucleotide) and VAF distribution plots for Isabl
ANNOT_SNVS results.

For each system id in the input file:
  1. Ask the Isabl API for the ANNOT_SNVS analysis whose target is that id
     (read-only GET requests; nothing in Isabl is modified).
  2. Read <storage_url>/pass/<id>_vs_<normal>.snvs.output.annot.tsv.gz
     (the annotated SNVs, after CaVEMan flagging; one row per variant).
  3. Split the SNVs into two sets:
       unfiltered  every SNV in the TSV
       filtered    NUMBER_OF_CALLERS == 3, or NUMBER_OF_CALLERS == 2 and
                   FLAGS_ALL is PASS (NUMBER_OF_CALLERS counts the callers
                   that PASSED the variant, i.e. PASSED_BY, not CALLED_BY)
  4. Write into <outdir>/<id>/:
       <id>.sbs96_unfiltered.png    SBS96 spectrum, unfiltered SNVs
       <id>.sbs96_filtered.png      SBS96 spectrum, filtered SNVs
       <id>.vaf_unfiltered.png      VAF density, unfiltered SNVs
       <id>.vaf_filtered.png        VAF density, filtered SNVs
       <id>.sbs96.tsv               the 96 counts of both sets
     (PNG by default; --format pdf or --format both for PDFs)
  5. Write <outdir>/summary.tsv with one row per id (OK / SKIPPED / FAILED).

The trinucleotide context comes from the TSV's CONTEXT_5 / CONTEXT_3
columns and the VAF from TARGET_VAF_MEAN (--vaf-column), so no reference
FASTA is needed.

Safety:
  * Input files are only ever opened read-only.
  * Nothing is written outside <outdir>.  Ids are validated so they cannot
    escape <outdir> (no '/', '..', etc.).
  * Existing outputs are never overwritten unless --overwrite is given.
    Files are written to a temp name and atomically renamed, so a crash never
    leaves a half-written plot behind.
  * If Isabl returns more than one candidate analysis, the id fails, unless
    --pick-latest is given.
  * The TSV is checked before plotting: required columns present, every row
    complete, caller codes recognised, contexts usable. Anything unexpected
    fails that id instead of making a misleading plot.
  * One bad id never stops the others; exit code is 1 if any id failed.

Examples:
  # check the Isabl lookup first (writes only summary.tsv)
  python isabl_snv_plots.py ids.txt out_dir --dry-run
  # make the plots
  python isabl_snv_plots.py ids.txt out_dir
  # redo ids that already have plots
  python isabl_snv_plots.py ids.txt out_dir --overwrite
"""

import argparse
import datetime
import glob
import gzip
import os
import re
import sys
import tempfile
import traceback
from collections import Counter

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #

ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
CALLER_CODES = {"C": "caveman", "M": "mutect", "S": "strelka"}
TSV_SUFFIX = ".snvs.output.annot.tsv.gz"
REQUIRED_COLUMNS = ("CHR", "START", "REF", "ALT", "CONTEXT_5", "CONTEXT_3",
                    "CALLED_BY", "NUMBER_OF_CALLERS", "FLAGS_ALL")
MISSING = ("", "NA", ".", "nan", "NaN", "None")
MAX_NO_CONTEXT = 0.01     # fail an id if more SNVs than this have no context
FILTER_RULE = "NUMBER_OF_CALLERS = 3, or 2 with FLAGS_ALL = PASS"
SETS = ("unfiltered", "filtered")

COMP = str.maketrans("ACGTN", "TGCAN")
BASES = "ACGT"
SUBS = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
# COSMIC SBS96 palette
SUB_COLORS = {
    "C>A": "#1EBFF0",
    "C>G": "#050708",
    "C>T": "#E62725",
    "T>A": "#CBCACB",
    "T>C": "#A1CF64",
    "T>G": "#EDC8C5",
}
# Canonical COSMIC channel order, e.g. A[C>A]A, A[C>A]C, ...
CHANNELS = [
    f"{five}[{sub}]{three}" for sub in SUBS for five in BASES for three in BASES
]


class SampleError(Exception):
    """A problem with one id that should not stop the others."""


def log(msg):
    ts = datetime.datetime.now().strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", file=sys.stderr, flush=True)


# --------------------------------------------------------------------------- #
# Input ids
# --------------------------------------------------------------------------- #


def read_ids(path):
    """Read one id per line. Blank lines and '#' comments are ignored."""
    ids, bad, seen = [], [], set()
    with open(path, "r") as fh:
        for lineno, line in enumerate(fh, 1):
            sid = line.split("#", 1)[0].strip()
            if not sid:
                continue
            if not ID_RE.match(sid) or ".." in sid:
                bad.append(f"line {lineno}: {sid!r}")
                continue
            if sid in seen:
                log(f"WARNING: duplicate id {sid} (line {lineno}) ignored")
                continue
            seen.add(sid)
            ids.append(sid)
    if bad:
        raise SystemExit(
            "ERROR: invalid id(s) in input file, fix them and rerun:\n  "
            + "\n  ".join(bad)
        )
    if not ids:
        raise SystemExit("ERROR: no ids found in input file")
    return ids


# --------------------------------------------------------------------------- #
# Isabl lookup (read-only)
# --------------------------------------------------------------------------- #


def find_analysis(sid, app_name, app_version, pick_latest):
    """Return the ANNOT_SNVS analysis for target `sid` (GET requests only)."""
    from isabl_cli import api  # imported lazily so --help works anywhere

    analyses = api.get_instances(
        "analyses",
        verbose=False,
        application__name=app_name,
        targets__system_id=sid,
    )
    if app_version:
        analyses = [a for a in analyses if a["application"]["version"] == app_version]
    if not analyses:
        raise SampleError(f"no {app_name} analysis found with target {sid}")

    succeeded = [a for a in analyses if a["status"] == "SUCCEEDED"]
    if not succeeded:
        states = ", ".join(f"pk {a['pk']}={a['status']}" for a in analyses)
        raise SampleError(f"no SUCCEEDED {app_name} analysis ({states})")

    succeeded.sort(key=lambda a: a["pk"])
    if len(succeeded) > 1:
        desc = "; ".join(
            f"pk {a['pk']} v{a['application']['version']} vs "
            + ",".join(r["system_id"] for r in a.get("references") or [])
            for a in succeeded
        )
        if not pick_latest:
            raise SampleError(
                f"{len(succeeded)} SUCCEEDED analyses ({desc}). Rerun with "
                "--pick-latest to use the highest pk, or --app-version to narrow"
            )
        log(f"  {sid}: {len(succeeded)} candidates ({desc}); using latest")
    return succeeded[-1]


def find_tsv(sid, storage_url):
    """Return pass/<sid>_vs_<normal>.snvs.output.annot.tsv.gz."""
    pass_dir = os.path.join(storage_url, "pass")
    if not os.path.isdir(pass_dir):
        raise SampleError(f"pass directory not found: {pass_dir}")
    sid_glob = glob.escape(sid)
    hits = sorted(
        set(glob.glob(os.path.join(pass_dir, f"{sid_glob}_vs_*{TSV_SUFFIX}")))
        | set(glob.glob(os.path.join(pass_dir, f"{sid_glob}{TSV_SUFFIX}")))
    )
    if not hits:
        raise SampleError(f"no {sid}*{TSV_SUFFIX} in {pass_dir}")
    if len(hits) > 1:
        raise SampleError(f"several {TSV_SUFFIX} files in {pass_dir}: {hits}")
    return hits[0]


# --------------------------------------------------------------------------- #
# Annotated TSV parsing
# --------------------------------------------------------------------------- #


def parse_callers(called_by, lineno):
    """'M,S' -> {'mutect', 'strelka'}. Unknown codes are an error."""
    if called_by in MISSING:
        return set()
    callers = set()
    for code in called_by.split(","):
        code = code.strip()
        if code not in CALLER_CODES:
            raise SampleError(
                f"line {lineno}: unknown caller code {code!r} in CALLED_BY "
                f"{called_by!r} (expected {', '.join(CALLER_CODES)})"
            )
        callers.add(CALLER_CODES[code])
    return callers


def parse_n_callers(value, lineno):
    """NUMBER_OF_CALLERS as an int (callers that passed the variant)."""
    try:
        n = int(float(value))
    except ValueError:
        raise SampleError(
            f"line {lineno}: NUMBER_OF_CALLERS is {value!r}, expected 0-3"
        ) from None
    if not 0 <= n <= len(CALLER_CODES):
        raise SampleError(f"line {lineno}: NUMBER_OF_CALLERS is {n}, expected 0-3")
    return n


def is_filtered(n_callers, flags_all):
    """Same as the R rule: NUMBER_OF_CALLERS == 3, or == 2 with FLAGS_ALL = PASS."""
    return n_callers == 3 or (n_callers == 2 and flags_all == "PASS")


def channel(context, ref, alt):
    """Pyrimidine-centred COSMIC channel, e.g. 'A[C>T]G'; None if ambiguous."""
    if len(context) != 3 or any(b not in BASES for b in context) or context[1] != ref:
        return None
    if ref in "GA":
        context = context.translate(COMP)[::-1]
        alt = alt.translate(COMP)
    return f"{context[0]}[{context[1]}>{alt}]{context[2]}"


def process_tsv(path, args):
    """Read the annotated TSV and build SBS96 counts and VAFs for both sets."""
    counts = {k: Counter() for k in SETS}
    vafs = {k: [] for k in SETS}
    n_set = Counter()
    vaf_missing = Counter()
    stats = Counter()
    callers_seen = set()
    seen = set()
    header = None

    with gzip.open(path, "rt") as fh:
        for lineno, line in enumerate(fh, 1):
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = {name: i for i, name in enumerate(fields)}
                needed = REQUIRED_COLUMNS + (args.vaf_column,)
                missing = [c for c in needed if c not in header]
                if missing:
                    raise SampleError(f"missing column(s) in TSV: {', '.join(missing)}")
                ncol = len(fields)
                col = {c: header[c] for c in needed}
                continue
            if len(fields) != ncol:
                raise SampleError(
                    f"line {lineno}: {len(fields)} fields, header has {ncol} "
                    "(truncated or corrupt file?)"
                )

            stats["rows"] += 1
            ref = fields[col["REF"]].upper()
            alt = fields[col["ALT"]].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                stats["not_snv"] += 1
                continue
            key = (fields[col["CHR"]], fields[col["START"]], ref, alt)
            if key in seen:
                stats["duplicate"] += 1
                continue
            seen.add(key)

            callers = parse_callers(fields[col["CALLED_BY"]], lineno)
            callers_seen |= callers
            n_callers = parse_n_callers(fields[col["NUMBER_OF_CALLERS"]], lineno)
            in_set = {"unfiltered": True,
                      "filtered": is_filtered(n_callers, fields[col["FLAGS_ALL"]])}

            c5 = fields[col["CONTEXT_5"]].upper()
            c3 = fields[col["CONTEXT_3"]].upper()
            if c5 and c5[-1] == ref:
                stats["context5_ends_with_ref"] += 1
            ch = channel(c5[-1:] + ref + c3[:1], ref, alt)
            if ch is None:
                stats["no_context"] += 1

            v = fields[col[args.vaf_column]]
            try:
                vaf = None if v in MISSING else float(v)
            except ValueError:
                vaf = None
            if vaf is not None and not 0 <= vaf <= 1:
                vaf = None

            stats["snvs"] += 1
            for k in SETS:
                if not in_set[k]:
                    continue
                n_set[k] += 1
                if ch is not None:
                    counts[k][ch] += 1
                if vaf is None:
                    vaf_missing[k] += 1
                else:
                    vafs[k].append(vaf)

    if header is None:
        raise SampleError("TSV is empty (no header line)")
    n = stats["snvs"]
    if n == 0:
        raise SampleError(f"0 SNVs in TSV ({dict(stats)})")
    if stats["no_context"] / n > MAX_NO_CONTEXT:
        raise SampleError(
            f"{stats['no_context']}/{n} SNVs have no usable trinucleotide context "
            "in CONTEXT_5/CONTEXT_3 (empty or not A/C/G/T)"
        )
    # CONTEXT_5 must hold the bases BEFORE the variant. By chance about 1/4 of
    # rows end with the REF base; if nearly all do, the column layout changed.
    if stats["context5_ends_with_ref"] / n > 0.9:
        raise SampleError(
            "CONTEXT_5 seems to include the variant base itself; the TSV layout "
            "has changed, so the trinucleotide context can't be trusted"
        )
    return {
        "counts": counts,
        "vafs": vafs,
        "n": n_set,
        "vaf_missing": vaf_missing,
        "stats": stats,
        "callers_seen": callers_seen,
    }


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #


def _umask_mode():
    mask = os.umask(0)
    os.umask(mask)
    return 0o666 & ~mask


def _save(fig, final_path, dpi):
    """Write to a temp file in the same dir, then atomically rename."""
    d, base = os.path.split(final_path)
    ext = os.path.splitext(base)[1]
    fd, tmp = tempfile.mkstemp(prefix=f".{base}.", suffix=ext, dir=d)
    os.close(fd)
    try:
        fig.savefig(tmp, dpi=dpi, bbox_inches="tight")
        os.chmod(tmp, _umask_mode())
        os.replace(tmp, final_path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def plot_sbs96(sid, counts, out_base, title, subtitle, dpi, exts):
    import matplotlib.pyplot as plt

    fig = draw_sbs96(sid, counts, title, subtitle)
    for ext in exts:
        _save(fig, f"{out_base}.{ext}", dpi)
    plt.close(fig)


def draw_sbs96(sid, counts, title, subtitle):
    """The SBS96 spectrum as a matplotlib figure (the caller closes it)."""
    import matplotlib.pyplot as plt

    values = [counts.get(c, 0) for c in CHANNELS]
    total = sum(values)
    colors = [SUB_COLORS[c[2:5]] for c in CHANNELS]

    fig, ax = plt.subplots(figsize=(18, 4.5))
    x = range(96)
    ax.bar(x, values, width=0.6, color=colors, edgecolor="none")
    ymax = max(values) * 1.15 if total else 1
    ax.set_ylim(0, ymax)
    ax.set_xlim(-0.5, 95.5)

    # coloured band + label per substitution class
    for i, sub in enumerate(SUBS):
        ax.add_patch(
            plt.Rectangle(
                (i * 16 - 0.4, ymax * 1.01), 15.8, ymax * 0.05,
                color=SUB_COLORS[sub], clip_on=False, transform=ax.transData,
            )
        )
        ax.text(i * 16 + 7.5, ymax * 1.09, sub, ha="center", va="bottom",
                fontsize=13, fontweight="bold")

    ax.set_xticks(list(x))
    ax.set_xticklabels(
        [f"{c[0]}{c[2]}{c[6]}" for c in CHANNELS],
        rotation=90, fontsize=7, family="monospace", color="#333333",
    )
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Number of SBS")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
    ax.set_axisbelow(True)
    # title has 3 lines; pad leaves room for the coloured class bands
    ax.set_title(f"{sid}: {title}   (n = {total:,} SNVs)\n{subtitle}",
                 loc="left", fontsize=10, pad=48)
    return fig


BW_FLOOR = 0.005


def gaussian_kde(values, grid, bandwidth="auto"):
    """Gaussian KDE using numpy only.

    bandwidth="auto": Silverman's robust rule, 0.9 * min(sd, IQR / 1.34) *
    n^-1/5, but at least BW_FLOOR. The IQR keeps a few high-VAF outliers from
    over-smoothing the main peak of low-purity samples; the floor stops large
    samples from showing spikes at VAFs that are simple fractions of the read
    depth (1/2, 1/3, 2/60, ...). A number sets the bandwidth directly.
    """
    import numpy as np

    x = np.asarray(values, dtype=float)
    n = x.size
    sd = x.std(ddof=1) if n > 1 else 0.0
    iqr = float(np.subtract(*np.percentile(x, [75, 25]))) if n > 1 else 0.0
    spread = min(sd, iqr / 1.34) if iqr > 0 else sd
    if bandwidth == "auto":
        bw = max(0.9 * spread * n ** (-1 / 5) if spread > 0 else 0.02, BW_FLOOR)
    else:
        bw = float(bandwidth)
    dens = np.zeros_like(grid)
    for start in range(0, n, 20000):      # chunk to keep memory bounded
        chunk = x[start:start + 20000]
        dens += np.exp(-0.5 * ((grid[:, None] - chunk[None, :]) / bw) ** 2).sum(axis=1)
    return dens / (n * bw * np.sqrt(2 * np.pi))


def kde_peaks(grid, dens, min_frac):
    """Indices of local maxima of `dens` whose prominence is at least
    `min_frac` of the tallest peak.

    Prominence = how far a peak rises above the higher of the two lowest
    points between it and a taller peak (or the edge) on each side. This
    ignores small wiggles on the shoulder of a big peak.
    """
    import numpy as np

    d = np.asarray(dens)
    if d.size < 3 or d.max() <= 0:
        return []
    maxima = [i for i in range(1, d.size - 1)
              if d[i] > d[i - 1] and d[i] >= d[i + 1]]
    top = d.max()
    peaks = []
    for i in maxima:
        left = i
        while left > 0 and d[left - 1] <= d[i]:
            left -= 1
        right = i
        while right < d.size - 1 and d[right + 1] <= d[i]:
            right += 1
        base = max(d[left:i + 1].min(), d[i:right + 1].min())
        if d[i] - base >= min_frac * top:
            peaks.append(i)
    return peaks


def vaf_xmax(vafs, setting):
    """Right edge of the VAF x-axis: a number, or 'auto'.

    auto = 99.5th percentile of the VAFs plus 10%, rounded up to 0.05,
    at least 0.25 and at most 1.
    """
    import math
    import numpy as np

    if setting != "auto":
        return float(setting)
    if not vafs:
        return 1.0
    q = float(np.percentile(vafs, 99.5)) * 1.1
    return min(1.0, max(0.25, math.ceil(q * 20) / 20))


def plot_vaf(sid, vafs, out_base, title, subtitle, caption, args, color):
    """Density histogram + KDE + median + labelled peaks. Returns the peak VAFs."""
    import matplotlib.pyplot as plt

    fig, peaks_x = draw_vaf(sid, vafs, title, subtitle, caption, args, color)
    for ext in args.exts:
        _save(fig, f"{out_base}.{ext}", args.dpi)
    plt.close(fig)
    return peaks_x


def draw_vaf(sid, vafs, title, subtitle, caption, args, color, markers=()):
    """The VAF density plot as (figure, peak VAFs); the caller closes the figure.

    `markers`: extra reference lines, (x, label, colour) each, e.g. the VAF
    expected from a purity estimate. Lines beyond the x-axis are left out.
    """
    import matplotlib.pyplot as plt
    import numpy as np

    xmax = vaf_xmax(vafs, args.vaf_xmax)
    peaks_x = []
    above = 0
    fig, ax = plt.subplots(figsize=(7, 4.5))
    if vafs:
        x = np.asarray(vafs, dtype=float)
        n = x.size
        above = int((x > xmax).sum())
        # Histogram normalised by ALL values, so the bars match the KDE even
        # when some VAFs lie to the right of the axis.
        edges = np.linspace(0, xmax, args.vaf_bins + 1)
        hist, _ = np.histogram(x, bins=edges)
        width = edges[1] - edges[0]
        bars = hist / (n * width)
        ax.bar(edges[:-1], bars, width=width, align="edge",
               color=color, alpha=0.35, edgecolor="white", linewidth=0.4)

        grid = np.linspace(0, 1, 2001)          # KDE over the full VAF range
        dens = gaussian_kde(x, grid, args.vaf_bandwidth)
        shown = grid <= xmax
        ax.plot(grid[shown], dens[shown], color=color, linewidth=1.8,
                label="density (KDE)")

        med = float(np.median(x))
        ax.axvline(med, color="#C44E52", linestyle="--", linewidth=1,
                   label=f"median {med:.2f}")

        if not args.no_peaks:
            ymax = dens[shown].max()
            first = True
            for i in kde_peaks(grid, dens, args.peak_min_frac):
                px = float(grid[i])
                if px > xmax:
                    continue
                peaks_x.append(round(px, 3))
                ax.axvline(px, color="#555555", linestyle=":", linewidth=0.9,
                           label="peak" if first else None)
                first = False
                ax.text(px + xmax * 0.01, min(dens[i], ymax) * 1.02, f"{px:.2f}",
                        fontsize=9, color="#333333", va="bottom")
        for mx, label, mcolor in markers:
            if mx is not None and 0 <= mx <= xmax:
                ax.axvline(mx, color=mcolor, linestyle="-.", linewidth=1.3, label=label)
        ax.set_ylim(0, max(dens[shown].max(), bars.max()) * 1.15)
        ax.legend(frameon=False, fontsize=9 if not markers else 7.5)
    else:
        ax.text(0.5, 0.5, "no VAF values", ha="center", transform=ax.transAxes)
        ax.set_ylim(bottom=0)
    ax.set_xlim(0, xmax)
    ax.set_xlabel("Variant allele fraction (tumour)")
    ax.set_ylabel("Density")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    cut = f"   |   x-axis cut at {xmax:.2f}: {above:,} SNVs above" if xmax < 1 else ""
    ax.set_title(f"{sid}: {title}   (n = {len(vafs):,})\n{subtitle}\n"
                 f"{caption}{cut}", loc="left", fontsize=8)
    return fig, peaks_x


def write_counts(path, counts):
    d, base = os.path.split(path)
    fd, tmp = tempfile.mkstemp(prefix=f".{base}.", dir=d)
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write("MutationType\t" + "\t".join(SETS) + "\n")
            for c in CHANNELS:
                fh.write(c + "".join(f"\t{counts[k].get(c, 0)}" for k in SETS) + "\n")
        os.chmod(tmp, _umask_mode())
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


SET_COLORS = {"unfiltered": "#4C72B0", "filtered": "#2A7F62"}


def missing_callers(res):
    """Callers that never appear in CALLED_BY."""
    return [c for c in CALLER_CODES.values() if c not in res["callers_seen"]]


def set_labels(tsv, res):
    """({set: (title, subtitle)}, missing callers) for the plot titles."""
    name = os.path.basename(tsv)
    absent = missing_callers(res)
    note = f"  [no {'/'.join(absent)} calls in this file]" if absent else ""
    labels = {
        "unfiltered": ("unfiltered SNVs", f"{name}\nall SNVs in the TSV"),
        "filtered": ("filtered SNVs", f"{name}\n{FILTER_RULE}{note}"),
    }
    return labels, absent


def vaf_caption(res, k, args):
    miss = res["vaf_missing"][k]
    return f"VAF: {args.vaf_column}" + (
        f" ({miss:,} SNVs without a VAF left out)" if miss else "")


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #


def run_one(sid, args):
    sample_dir = os.path.join(args.outdir, sid)
    # guard: the resolved sample dir must be a direct child of outdir
    if os.path.dirname(os.path.realpath(sample_dir)) != os.path.realpath(args.outdir):
        raise SampleError(f"refusing to write outside {args.outdir}")

    outputs = [os.path.join(sample_dir, f"{sid}.{kind}_{k}.{e}")
               for kind in ("sbs96", "vaf") for k in SETS for e in args.exts]
    if not args.overwrite and all(os.path.exists(p) for p in outputs):
        return "SKIPPED", "", "outputs exist (use --overwrite to redo)"

    analysis = find_analysis(sid, args.app_name, args.app_version, args.pick_latest)
    tsv = find_tsv(sid, analysis["storage_url"])
    log(f"  {sid}: analysis pk {analysis['pk']} -> {tsv}")
    if args.dry_run:
        return "DRY_RUN", tsv, f"analysis pk {analysis['pk']}"

    res = process_tsv(tsv, args)

    os.makedirs(sample_dir, exist_ok=True)
    labels, absent = set_labels(tsv, res)
    peaks = {}
    for k in SETS:
        title, subtitle = labels[k]
        plot_sbs96(sid, res["counts"][k], os.path.join(sample_dir, f"{sid}.sbs96_{k}"),
                   title, subtitle, args.dpi, args.exts)
        peaks[k] = plot_vaf(sid, res["vafs"][k], os.path.join(sample_dir, f"{sid}.vaf_{k}"),
                            title, subtitle, vaf_caption(res, k, args), args, SET_COLORS[k])
    write_counts(os.path.join(sample_dir, f"{sid}.sbs96.tsv"), res["counts"])

    st = res["stats"]
    msg = (f"rows={st['rows']} snvs={st['snvs']} "
           f"unfiltered={res['n']['unfiltered']} filtered={res['n']['filtered']} "
           f"no_context={st['no_context']} not_snv={st['not_snv']} "
           f"duplicates={st['duplicate']} "
           f"vaf_missing={res['vaf_missing']['unfiltered']} "
           f"callers={','.join(sorted(res['callers_seen'])) or '-'} "
           f"vaf_peaks_unfiltered={','.join(map(str, peaks['unfiltered'])) or '-'} "
           f"vaf_peaks_filtered={','.join(map(str, peaks['filtered'])) or '-'}")
    if absent:
        msg += f" WARNING=no_{'_'.join(absent)}_calls"
    return "OK", tsv, msg


def _xmax_arg(value):
    if value == "auto":
        return value
    try:
        v = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("must be 'auto' or a number in (0, 1]")
    if not 0 < v <= 1:
        raise argparse.ArgumentTypeError("must be 'auto' or a number in (0, 1]")
    return v


def _bw_arg(value):
    if value == "auto":
        return value
    try:
        v = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("must be 'auto' or a number > 0")
    if v <= 0:
        raise argparse.ArgumentTypeError("must be 'auto' or a number > 0")
    return v


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                     argparse.RawDescriptionHelpFormatter):
    """Show defaults and keep the line breaks of the description."""


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=_HelpFormatter,
    )
    p.add_argument("ids_file",
                   help="text file with one Isabl system id (the tumour target of "
                        "ANNOT_SNVS) per line; blank lines and '#' comments are ignored")
    p.add_argument("outdir",
                   help="output folder; created if missing, one sub-folder per id")
    add_vaf_args(p)
    add_lookup_args(p)

    g = p.add_argument_group("run control")
    g.add_argument("--overwrite", action="store_true",
                   help="redo ids whose plots already exist in the chosen --format "
                        "(by default they are SKIPPED)")
    g.add_argument("--dry-run", action="store_true",
                   help="only look up the analyses and TSVs; writes nothing except "
                        "summary.tsv")

    g = p.add_argument_group("output format")
    g.add_argument("--format", default="png", choices=("png", "pdf", "both"),
                   help="file type of the plots: png, pdf, or both")
    g.add_argument("--dpi", type=int, default=200,
                   help="resolution of the PNG files (PDFs are vector graphics)")
    args = p.parse_args(argv)
    args.exts = ("png", "pdf") if args.format == "both" else (args.format,)
    return args


def add_vaf_args(p):
    """The VAF options, shared with isabl_tf_assessment.py."""
    g = p.add_argument_group("VAF")
    g.add_argument("--vaf-column", default="TARGET_VAF_MEAN",
                   help="TSV column with the tumour VAF, e.g. TARGET_VAF_MEAN (mean "
                        "of the callers) or strelka_TARGET_VAF / mutect_TARGET_VAF / "
                        "caveman_TARGET_VAF. SNVs with an empty value are left out of "
                        "the VAF plots (still counted in the SBS96 plots)")
    g.add_argument("--vaf-bins", type=int, default=50,
                   help="number of histogram bins between 0 and the x-axis limit, "
                        "drawn behind the density curve")
    g.add_argument("--vaf-xmax", default="auto", type=_xmax_arg,
                   help="right edge of the VAF x-axis: a number in (0, 1], or "
                        "'auto' = 99.5th percentile of the VAFs + 10%%, rounded up "
                        "to 0.05, between 0.25 and 1. The number of SNVs beyond the "
                        "edge is shown in the title. Use 1 for the full range")
    g.add_argument("--vaf-bandwidth", default="auto", type=_bw_arg,
                   help="smoothing of the density curve (Gaussian KDE bandwidth, "
                        "in VAF units). 'auto' = Silverman's robust rule, at least "
                        f"{BW_FLOOR}. Larger = smoother")
    g.add_argument("--peak-min-frac", type=float, default=0.1,
                   help="label a density peak only if it rises at least this "
                        "fraction of the tallest peak above the valleys around it "
                        "(its prominence). Lower = more peaks labelled")
    g.add_argument("--no-peaks", action="store_true",
                   help="don't mark or label density peaks")
    return g


def add_lookup_args(p, title="Isabl lookup (read-only)"):
    """The ANNOT_SNVS lookup options, shared with isabl_tf_assessment.py."""
    g = p.add_argument_group(title)
    g.add_argument("--app-name", default="ANNOT_SNVS",
                   help="Isabl application name to look for")
    g.add_argument("--app-version", default=None,
                   help="only use analyses of this application version, e.g. 3.0.0; "
                        "None = any version")
    g.add_argument("--pick-latest", action="store_true",
                   help="if several SUCCEEDED analyses match an id, use the one with "
                        "the highest pk instead of failing that id")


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

    summary = os.path.join(args.outdir, "summary.tsv")
    fd, tmp = tempfile.mkstemp(prefix=".summary.", dir=args.outdir)
    with os.fdopen(fd, "w") as fh:
        fh.write("system_id\tstatus\tinput_tsv\tdetails\n")
        for r in rows:
            fh.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")
    os.chmod(tmp, _umask_mode())
    os.replace(tmp, summary)

    n_failed = sum(r[1] == "FAILED" for r in rows)
    log(f"done: {len(rows) - n_failed} ok/skipped, {n_failed} failed. See {summary}")
    return 1 if n_failed else 0


if __name__ == "__main__":
    sys.exit(main())
