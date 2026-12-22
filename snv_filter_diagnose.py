#!/usr/bin/env python3
"""
Explain why the "filtered" SNV set of isabl_snv_plots.py is as big as it is.

Usage:
    python snv_filter_diagnose.py <id>_vs_<normal>.snvs.output.annot.tsv.gz

Uses the same rule as isabl_snv_plots.py (NUMBER_OF_CALLERS = 3, or = 2 with
FLAGS_ALL = PASS) and reports, for the filtered set:
  * which branch of the rule let each SNV in, and the CALLED_BY / PASSED_BY mix
  * the FLAGS_ALL flags carried by SNVs that got in through the 3-caller branch
  * germline signals: population AF (gnomAD/1000G), dbSNP ids, VAF in normal,
    tumour VAF near 0.5 / 1.0
  * normal depth, substitution classes, per-chromosome counts
Reads the file only; writes nothing.
"""
import csv
import gzip
import statistics
import sys
from collections import Counter

csv.field_size_limit(sys.maxsize)

BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")
CALLERS = {"C", "M", "S"}


def fnum(v):
    try:
        x = float(v)
        return None if x != x else x
    except (TypeError, ValueError):
        return None


def codes(v):
    return {c.strip() for c in (v or "").split(",") if c.strip() in CALLERS}


def pop_af(row):
    vals = [fnum(row.get(c)) for c in ("VEP_MAX_AF", "VEP_gnomAD_AF", "VEP_AF")]
    vals = [v for v in vals if v is not None]
    return max(vals) if vals else None


def pct(n, d):
    return f"{n:>9,}  ({100 * n / d:5.1f}%)" if d else f"{n:>9,}"


def main(path):
    total = 0
    n = 0
    branch = Counter()
    called = Counter()
    passed = Counter()
    flags_3caller = Counter()
    flags_all_values = Counter()
    sub = Counter()
    chrom = Counter()
    germ = Counter()
    normal_depths = []

    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        reader = csv.DictReader((l for l in fh if not l.startswith("##")), delimiter="\t")
        for row in reader:
            ref, alt = row["REF"].upper(), row["ALT"].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                continue
            total += 1
            cb = codes(row["CALLED_BY"])
            flags = row["FLAGS_ALL"]
            noc = fnum(row.get("NUMBER_OF_CALLERS"))
            if noc == 3:
                branch["NUMBER_OF_CALLERS = 3 (FLAGS_ALL ignored)"] += 1
                for f in flags.split(","):
                    flags_3caller[f or "<empty>"] += 1
            elif noc == 2 and flags == "PASS":
                branch["NUMBER_OF_CALLERS = 2 + PASS"] += 1
            else:
                continue
            n += 1

            called[",".join(sorted(cb))] += 1
            passed[",".join(sorted(codes(row.get("PASSED_BY")))) or "<none>"] += 1
            flags_all_values[flags] += 1

            s = f"{ref}>{alt}" if ref in "CT" else f"{ref.translate(COMP)}>{alt.translate(COMP)}"
            sub[s] += 1
            chrom[row["CHR"]] += 1

            af = pop_af(row)
            if af is not None and af >= 0.001:
                germ["population AF >= 0.1% (gnomAD/1000G)"] += 1
            if "rs" in (row.get("VEP_Existing_variation") or ""):
                germ["has a dbSNP rs id"] += 1
            nv = fnum(row.get("REFERENCE_VAF_MEAN"))
            if nv is not None and nv > 0:
                germ["any alt reads in normal (REFERENCE_VAF_MEAN > 0)"] += 1
            if nv is not None and nv >= 0.05:
                germ["normal VAF >= 5%"] += 1
            tv = fnum(row.get("TARGET_VAF_MEAN"))
            if tv is not None and 0.4 <= tv <= 0.6:
                germ["tumour VAF 0.4-0.6"] += 1
            if tv is not None and tv >= 0.9:
                germ["tumour VAF >= 0.9"] += 1
            for flag in ("FLAG_germline_risk", "FLAG_panel_of_normals"):
                if (row.get(flag) or "").strip() not in ("", "0", "False", "FALSE", "NA", "."):
                    germ[flag] += 1

            depths = [fnum(row.get(f"{c}_REFERENCE_DEPTH")) for c in ("mutect", "strelka", "caveman")]
            depths = [d for d in depths if d is not None]
            if depths:
                normal_depths.append(max(depths))

    print(f"file: {path}")
    print(f"SNVs in TSV:      {total:>9,}")
    print(f"filtered set:     {n:>9,}")
    if not n:
        return

    def block(title, counter, top=12):
        print(f"\n{title}")
        for k, v in counter.most_common(top):
            print(f"  {pct(v, n)}  {k}")

    block("why each SNV is in the filtered set", branch)
    block("CALLED_BY", called)
    block("PASSED_BY (callers that passed it)", passed)
    block("FLAGS_ALL values", flags_all_values, 8)
    if flags_3caller:
        print("\nflags on 3-caller SNVs (these skip the PASS check)")
        b3 = branch["NUMBER_OF_CALLERS = 3 (FLAGS_ALL ignored)"]
        for k, v in flags_3caller.most_common(12):
            print(f"  {pct(v, b3)}  {k}")
    block("germline / artefact signals", germ)
    if normal_depths:
        q = statistics.quantiles(normal_depths, n=4)
        low = sum(d < 10 for d in normal_depths)
        print(f"\nnormal depth: median {statistics.median(normal_depths):.0f}, "
              f"IQR {q[0]:.0f}-{q[2]:.0f}, depth < 10 at {pct(low, len(normal_depths)).strip()}")
    block("substitution classes", sub, 6)
    block("chromosomes (top 8)", chrom, 8)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
