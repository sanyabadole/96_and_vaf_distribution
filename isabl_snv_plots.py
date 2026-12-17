#!/usr/bin/env python3
"""
Make SBS96 (COSMIC-style trinucleotide) and VAF distribution plots for Isabl
ANNOT_SNVS results.

For each system id in the input file:
  1. Ask the Isabl API for the ANNOT_SNVS analysis whose target is that id
     (read-only GET requests; nothing in Isabl is modified).
  2. Find <storage_url>/merged/<id>_vs_<normal>.snvs.pass.flagged.vcf.gz
     (the merged SNVs after CaVEMan flagging; --unflagged uses
     .snvs.pass.vcf.gz instead)
  3. Write into <outdir>/<id>/:
       <id>.sbs96_all_pass.png     SBS96 spectrum, all PASS SNVs
       <id>.sbs96_high_conf.png    SBS96 spectrum, high-confidence SNVs
                                   (PASS and called by >= 2 callers)
       <id>.vaf_all_pass.png       VAF density, all PASS SNVs
       <id>.vaf_high_conf.png      VAF density, high-confidence SNVs
     (PNG by default; --format pdf or --format both for PDFs)
       <id>.sbs96.tsv                    the 96 counts of both sets
  4. Write <outdir>/summary.tsv with one row per id (OK / SKIPPED / FAILED).

Safety:
  * Input VCFs and the reference FASTA are only ever opened read-only.
  * Nothing is written outside <outdir>.  Ids are validated so they cannot
    escape <outdir> (no '/', '..', etc.).
  * Existing outputs are never overwritten unless --overwrite is given.
    Files are written to a temp name and atomically renamed, so a crash never
    leaves a half-written plot behind.
  * If Isabl returns more than one candidate analysis, the id fails, unless
    --pick-latest is given.
  * The REF base of every variant is checked against the reference FASTA. If
    too many mismatch (wrong genome build), the id fails instead of making a
    misleading plot.
  * One bad id never stops the others; exit code is 1 if any id failed.

Examples:
  # check the Isabl lookup first (writes only summary.tsv)
  python isabl_snv_plots.py ids.txt out_dir --dry-run
  # make the plots
  python isabl_snv_plots.py ids.txt out_dir \\
      --reference /path/to/GRCh37d5/genome/gr37.fasta
  # redo ids that already have plots
  python isabl_snv_plots.py ids.txt out_dir --reference ... --overwrite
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
CALLERS = ("caveman", "mutect", "strelka")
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


def find_vcf(sid, storage_url, flagged=True):
    """Return merged/<sid>_vs_<normal>.snvs.pass[.flagged].vcf.gz.

    With flagged=True a missing flagged file is an error: we never fall back
    to the unflagged file silently, so a batch never mixes the two.
    """
    merged = os.path.join(storage_url, "merged")
    if not os.path.isdir(merged):
        raise SampleError(f"merged directory not found: {merged}")
    suffix = ".snvs.pass.flagged.vcf.gz" if flagged else ".snvs.pass.vcf.gz"
    sid_glob = glob.escape(sid)
    hits = sorted(
        set(glob.glob(os.path.join(merged, f"{sid_glob}_vs_*{suffix}")))
        | set(glob.glob(os.path.join(merged, f"{sid_glob}{suffix}")))
    )
    if not hits:
        hint = (" (CaVEMan flagging may not have run for this analysis; use "
                "--unflagged to read the unflagged file on purpose)") if flagged else ""
        raise SampleError(f"no {sid}*{suffix} in {merged}{hint}")
    if len(hits) > 1:
        raise SampleError(f"several {suffix} files in {merged}: {hits}")
    return hits[0]


# --------------------------------------------------------------------------- #
# Reference FASTA (indexed, read-only, no external dependencies)
# --------------------------------------------------------------------------- #


class IndexedFasta:
    """Minimal random-access reader using the samtools .fai index."""

    def __init__(self, path):
        fai = path + ".fai"
        if not os.path.isfile(path):
            raise SampleError(f"reference FASTA not found: {path}")
        if not os.path.isfile(fai):
            raise SampleError(f"reference index not found: {fai} (samtools faidx)")
        if path.endswith(".gz"):
            raise SampleError("gzipped FASTA is not supported; use the plain .fa")
        self.path = path
        self.index = {}
        with open(fai) as fh:
            for line in fh:
                name, length, offset, linebases, linewidth = line.split("\t")[:5]
                self.index[name] = tuple(
                    map(int, (length, offset, linebases, linewidth))
                )
        self.fh = open(path, "rb")

    def close(self):
        self.fh.close()

    def resolve(self, chrom):
        if chrom in self.index:
            return chrom
        alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
        if alt in self.index:
            return alt
        if chrom in ("MT", "chrM"):
            for c in ("MT", "chrM", "M"):
                if c in self.index:
                    return c
        return None

    def fetch(self, chrom, start, end):
        """0-based half-open [start, end). Returns '' if out of range."""
        length, offset, linebases, linewidth = self.index[chrom]
        if start < 0 or end > length:
            return ""
        first = offset + (start // linebases) * linewidth + start % linebases
        last = offset + ((end - 1) // linebases) * linewidth + (end - 1) % linebases
        self.fh.seek(first)
        raw = self.fh.read(last - first + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()


# --------------------------------------------------------------------------- #
# VCF parsing
# --------------------------------------------------------------------------- #


def _fmt(format_keys, sample_field):
    if sample_field in (".", "./.", ""):
        return {}
    return dict(zip(format_keys, sample_field.split(":")))


def _num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None  # drop NaN


def vaf_strelka(f, ref, alt):
    """Strelka SNV VAF from tier-1 base counts: alt / (ref + alt)."""
    try:
        r = int(f[f"{ref}U"].split(",")[0])
        a = int(f[f"{alt}U"].split(",")[0])
    except (KeyError, ValueError):
        return None
    return a / (r + a) if r + a > 0 else None


def vaf_mutect(f, ref, alt):
    return _num(f.get("AF", "").split(",")[0])


def vaf_caveman(f, ref, alt):
    return _num(f.get("PM"))


VAF_FUNCS = {"strelka": vaf_strelka, "mutect": vaf_mutect, "caveman": vaf_caveman}


def parse_vcf(vcf, pass_only, vaf_order):
    """Yield (chrom, pos, ref, alt, vaf, vaf_source, n_callers) for SNVs."""
    header_ref = None
    tumor_cols = {}
    stats = Counter()

    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                if line.startswith("##reference="):
                    header_ref = line.strip().split("=", 1)[1]
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                for i, c in enumerate(cols):
                    for caller in CALLERS:
                        if c.lower() in (f"{caller}_tumor", f"{caller}_tumour"):
                            tumor_cols[caller] = i
                if not tumor_cols:
                    raise SampleError(f"no <caller>_TUMOR columns in VCF header: {cols[9:]}")
                yield ("__header__", header_ref, tumor_cols)
                continue

            stats["records"] += 1
            p = line.rstrip("\n").split("\t")
            ref, alt, filt, info = p[3].upper(), p[4].upper(), p[6], p[7]
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                stats["not_snv"] += 1
                continue
            if pass_only and filt != "PASS":
                stats["filtered_not_pass"] += 1
                continue
            info_flags = set(info.split(";"))
            n_callers = sum(f"PASSED_{c}" in info_flags for c in CALLERS)

            keys = p[8].split(":")
            vaf, src = None, None
            for caller in vaf_order:
                if caller in tumor_cols:
                    f = _fmt(keys, p[tumor_cols[caller]])
                    v = VAF_FUNCS[caller](f, ref, alt) if f else None
                    if v is not None:
                        vaf, src = v, caller
                        break
            stats["kept"] += 1
            yield (p[0], int(p[1]), ref, alt, vaf, src, n_callers)

    yield ("__stats__", stats, None)


# --------------------------------------------------------------------------- #
# SBS96 / VAF computation
# --------------------------------------------------------------------------- #


def channel(context, ref, alt):
    """Pyrimidine-centred COSMIC channel, e.g. 'A[C>T]G'; None if ambiguous."""
    if len(context) != 3 or "N" in context or context[1] != ref:
        return None
    if ref in "GA":
        context = context.translate(COMP)[::-1]
        alt = alt.translate(COMP)
    return f"{context[0]}[{context[1]}>{alt}]{context[2]}"


def process_vcf(vcf, reference_override, args):
    counts = {"all": Counter(), "hc": Counter()}   # SBS96 per variant set
    vafs = {"all": [], "hc": []}
    vaf_src = {"all": Counter(), "hc": Counter()}
    n_hc = 0
    fasta = None
    ref_path = None
    mismatches = no_context = 0
    stats = Counter()
    vaf_order = [args.vaf_caller] + [c for c in CALLERS if c != args.vaf_caller]
    if args.vaf_no_fallback:
        vaf_order = [args.vaf_caller]

    try:
        for rec in parse_vcf(vcf, not args.include_non_pass, vaf_order):
            if rec[0] == "__header__":
                ref_path = reference_override or rec[1]
                if not ref_path:
                    raise SampleError("VCF has no ##reference= line; pass --reference")
                if not reference_override and not os.path.isabs(ref_path):
                    raise SampleError(
                        f"VCF header gives only a relative reference ({ref_path!r}); "
                        "pass the full path with --reference /path/to/" +
                        os.path.basename(ref_path)
                    )
                fasta = IndexedFasta(ref_path)
                continue
            if rec[0] == "__stats__":
                stats = rec[1]
                continue

            chrom, pos, ref, alt, vaf, src, n_callers = rec
            hc = n_callers >= args.min_callers
            n_hc += hc
            if vaf is not None:
                vafs["all"].append(vaf)
                vaf_src["all"][src] += 1
                if hc:
                    vafs["hc"].append(vaf)
                    vaf_src["hc"][src] += 1

            # The reference sanity checks run on every SNV.

            fchrom = fasta.resolve(chrom)
            if fchrom is None:
                no_context += 1
                continue
            ctx = fasta.fetch(fchrom, pos - 2, pos + 1)
            if len(ctx) == 3 and ctx[1] != ref:
                mismatches += 1
                continue
            ch = channel(ctx, ref, alt)
            if ch is None:
                no_context += 1
                continue
            counts["all"][ch] += 1
            if hc:
                counts["hc"][ch] += 1
    finally:
        if fasta:
            fasta.close()

    kept = stats.get("kept", 0)
    if kept == 0:
        raise SampleError(f"0 SNVs left after filtering ({dict(stats)})")
    if mismatches / kept > args.max_ref_mismatch:
        raise SampleError(
            f"{mismatches}/{kept} variants have REF different from {ref_path}: "
            "wrong reference genome? Use --reference with the right FASTA"
        )
    if no_context / kept > args.max_ref_mismatch:
        raise SampleError(
            f"{no_context}/{kept} variants have no usable trinucleotide context in "
            f"{ref_path} (contig missing, out of range or N): wrong reference genome?"
        )
    return {
        "counts": counts,
        "vafs": vafs,
        "vaf_src": vaf_src,
        "stats": stats,
        "n_hc": n_hc,
        "mismatches": mismatches,
        "no_context": no_context,
        "reference": ref_path,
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
        rotation=90, fontsize=7, family="monospace",
    )
    for lbl, c in zip(ax.get_xticklabels(), CHANNELS):
        lbl.set_color("#333333")
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Number of SBS")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_title(f"{sid}: {title}   (n = {total:,} SNVs)\n{subtitle}",
                 loc="left", fontsize=10, pad=48)
    # (title has 3 lines; pad leaves room for the coloured class bands)

    for ext in exts:
        _save(fig, f"{out_base}.{ext}", dpi)
    plt.close(fig)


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


def plot_vaf(sid, vafs, vaf_src, out_base, title, subtitle, args, color):
    """Density histogram + KDE + median + labelled peaks. Returns the peak VAFs."""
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
        ax.set_ylim(0, max(dens[shown].max(), bars.max()) * 1.15)
        ax.legend(frameon=False, fontsize=9)
    else:
        ax.text(0.5, 0.5, "no VAF values", ha="center", transform=ax.transAxes)
        ax.set_ylim(bottom=0)
    ax.set_xlim(0, xmax)
    ax.set_xlabel("Variant allele fraction (tumour)")
    ax.set_ylabel("Density")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    src = ", ".join(f"{k} {v:,}" for k, v in vaf_src.most_common())
    cut = f"   |   x-axis cut at {xmax:.2f}: {above:,} SNVs above" if xmax < 1 else ""
    ax.set_title(f"{sid}: {title}   (n = {len(vafs):,})\n{subtitle}\n"
                 f"VAF from: {src or '-'}{cut}", loc="left", fontsize=8)

    for ext in args.exts:
        _save(fig, f"{out_base}.{ext}", args.dpi)
    plt.close(fig)
    return peaks_x


def write_counts(path, counts_all, counts_hc):
    d, base = os.path.split(path)
    fd, tmp = tempfile.mkstemp(prefix=f".{base}.", dir=d)
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write("MutationType\tall_pass\thigh_conf\n")
            for c in CHANNELS:
                fh.write(f"{c}\t{counts_all.get(c, 0)}\t{counts_hc.get(c, 0)}\n")
        os.chmod(tmp, _umask_mode())
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #


def run_one(sid, args):
    sample_dir = os.path.join(args.outdir, sid)
    # guard: the resolved sample dir must be a direct child of outdir
    if os.path.dirname(os.path.realpath(sample_dir)) != os.path.realpath(args.outdir):
        raise SampleError(f"refusing to write outside {args.outdir}")

    outputs = [os.path.join(sample_dir, f"{sid}.{k}.{e}")
               for k in ("sbs96_all_pass", "sbs96_high_conf",
                         "vaf_all_pass", "vaf_high_conf")
               for e in args.exts]
    if not args.overwrite and all(os.path.exists(p) for p in outputs):
        return "SKIPPED", "", "outputs exist (use --overwrite to redo)"

    analysis = find_analysis(sid, args.app_name, args.app_version, args.pick_latest)
    vcf = find_vcf(sid, analysis["storage_url"], flagged=not args.unflagged)
    log(f"  {sid}: analysis pk {analysis['pk']} -> {vcf}")
    if args.dry_run:
        return "DRY_RUN", vcf, f"analysis pk {analysis['pk']}"

    res = process_vcf(vcf, args.reference, args)

    os.makedirs(sample_dir, exist_ok=True)
    base = "PASS" if not args.include_non_pass else "any FILTER"
    hc_filt = f"{base}, called by >= {args.min_callers} of caveman/mutect/strelka"
    name = os.path.basename(vcf)
    all_title = "all PASS SNVs" if not args.include_non_pass else "all SNVs"
    all_filt = f"{base}, any caller"
    plot_sbs96(sid, res["counts"]["all"],
               os.path.join(sample_dir, f"{sid}.sbs96_all_pass"),
               all_title, f"{name}\n{all_filt}", args.dpi, args.exts)
    plot_sbs96(sid, res["counts"]["hc"],
               os.path.join(sample_dir, f"{sid}.sbs96_high_conf"),
               "high-confidence SNVs", f"{name}\n{hc_filt}", args.dpi, args.exts)
    peaks_all = plot_vaf(sid, res["vafs"]["all"], res["vaf_src"]["all"],
                         os.path.join(sample_dir, f"{sid}.vaf_all_pass"),
                         all_title, f"{name}\n{all_filt}", args, "#4C72B0")
    peaks_hc = plot_vaf(sid, res["vafs"]["hc"], res["vaf_src"]["hc"],
                        os.path.join(sample_dir, f"{sid}.vaf_high_conf"),
                        "high-confidence SNVs", f"{name}\n{hc_filt}", args, "#2A7F62")
    write_counts(os.path.join(sample_dir, f"{sid}.sbs96.tsv"),
                 res["counts"]["all"], res["counts"]["hc"])

    st = res["stats"]
    msg = (f"records={st.get('records', 0)} pass_snvs={st.get('kept', 0)} "
           f"high_conf={res['n_hc']} "
           f"sbs96_all={sum(res['counts']['all'].values())} "
           f"sbs96_hc={sum(res['counts']['hc'].values())} "
           f"ref_mismatch={res['mismatches']} no_context={res['no_context']} "
           f"vaf_peaks_all={','.join(map(str, peaks_all)) or '-'} "
           f"vaf_peaks_hc={','.join(map(str, peaks_hc)) or '-'}")
    return "OK", vcf, msg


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

    g = p.add_argument_group("input file")
    g.add_argument("--unflagged", action="store_true",
                   help="read merged/*.snvs.pass.vcf.gz (before CaVEMan flagging) "
                        "instead of the default merged/*.snvs.pass.flagged.vcf.gz. "
                        "The unflagged file still contains artifacts that flagging "
                        "removes, so only use this on purpose")

    g = p.add_argument_group("variant selection")
    g.add_argument("--min-callers", type=int, default=2, choices=(2, 3),
                   help="'high confidence' = FILTER is PASS and PASSED_<caller> is set "
                        "by at least this many of caveman/mutect/strelka. Used for the "
                        "high-confidence SBS96 and VAF plots")
    g.add_argument("--include-non-pass", action="store_true",
                   help="also keep records whose FILTER column is not PASS, in both "
                        "the 'all' and the high-confidence sets")

    g = p.add_argument_group("VAF")
    g.add_argument("--vaf-caller", default="strelka", choices=CALLERS,
                   help="caller whose tumour VAF is tried first. strelka: tier-1 "
                        "alt/(ref+alt) counts; mutect: FORMAT/AF; caveman: FORMAT/PM")
    g.add_argument("--vaf-no-fallback", action="store_true",
                   help="only use --vaf-caller; variants it has no VAF for are left "
                        "out of the VAF plots (still counted in the SBS96 plots)")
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

    g = p.add_argument_group("Isabl lookup (read-only)")
    g.add_argument("--app-name", default="ANNOT_SNVS",
                   help="Isabl application name to look for")
    g.add_argument("--app-version", default=None,
                   help="only use analyses of this application version, e.g. 3.0.0; "
                        "None = any version")
    g.add_argument("--pick-latest", action="store_true",
                   help="if several SUCCEEDED analyses match an id, use the one with "
                        "the highest pk instead of failing that id")

    g = p.add_argument_group("reference genome")
    g.add_argument("--reference", default=None,
                   help="indexed FASTA (needs a .fai next to it) used for the "
                        "trinucleotide context. None = the ##reference= path in the "
                        "VCF header, which must then be an absolute path")
    g.add_argument("--max-ref-mismatch", type=float, default=0.01,
                   help="fail an id if more than this fraction of variants have a REF "
                        "base that disagrees with the FASTA, or no context in it "
                        "(protects against using the wrong genome build)")

    g = p.add_argument_group("run control")
    g.add_argument("--overwrite", action="store_true",
                   help="redo ids whose plots already exist in the chosen --format "
                        "(by default they are SKIPPED)")
    g.add_argument("--dry-run", action="store_true",
                   help="only look up the analyses and VCFs; writes nothing except "
                        "summary.tsv")
    g = p.add_argument_group("output format")
    g.add_argument("--format", default="png", choices=("png", "pdf", "both"),
                   help="file type of the plots: png, pdf, or both")
    g.add_argument("--dpi", type=int, default=200,
                   help="resolution of the PNG files (PDFs are vector graphics)")
    args = p.parse_args(argv)
    args.exts = ("png", "pdf") if args.format == "both" else (args.format,)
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
    rows = []
    for i, sid in enumerate(ids, 1):
        log(f"[{i}/{len(ids)}] {sid}")
        try:
            status, vcf, msg = run_one(sid, args)
        except SampleError as e:
            status, vcf, msg = "FAILED", "", str(e)
        except Exception as e:  # never let one id kill the batch
            status, vcf, msg = "FAILED", "", f"{type(e).__name__}: {e}"
            traceback.print_exc()
        log(f"  {sid}: {status} {msg}")
        rows.append((sid, status, vcf, msg))

    summary = os.path.join(args.outdir, "summary.tsv")
    fd, tmp = tempfile.mkstemp(prefix=".summary.", dir=args.outdir)
    with os.fdopen(fd, "w") as fh:
        fh.write("system_id\tstatus\tvcf\tdetails\n")
        for r in rows:
            fh.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")
    os.chmod(tmp, _umask_mode())
    os.replace(tmp, summary)

    n_failed = sum(r[1] == "FAILED" for r in rows)
    log(f"done: {len(rows) - n_failed} ok/skipped, {n_failed} failed. See {summary}")
    return 1 if n_failed else 0


if __name__ == "__main__":
    sys.exit(main())
