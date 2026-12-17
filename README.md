# 96_and_vaf_distribution

Make COSMIC-style SBS96 (trinucleotide) spectra and tumour VAF density plots for
a list of Isabl system ids, using the merged `ANNOT_SNVS` output.

## What it does

For every system id (tumour target) in the input file:

1. Looks up the `ANNOT_SNVS` analysis in Isabl. It only reads from Isabl and never changes anything there.
2. Reads `<analysis dir>/merged/<id>_vs_<normal>.snvs.pass.vcf.gz`.
3. Writes the plots into `<outdir>/<id>/`.

```
<outdir>/
├── summary.tsv                      one row per id: OK / SKIPPED / FAILED / DRY_RUN
└── <id>/
    ├── <id>.sbs96.pdf / .png        96-channel spectrum (high-confidence SNVs)
    ├── <id>.sbs96.tsv               the 96 counts behind the plot
    ├── <id>.vaf_all_pass.pdf / .png VAF density, all PASS SNVs
    └── <id>.vaf_high_conf.pdf / .png VAF density, high-confidence SNVs
```

**High confidence** means `FILTER == PASS` and the SNV is called (`PASSED_<caller>`)
by at least 2 of CaVEMan, Mutect and Strelka. You can change the threshold with `--min-callers`.

**VAF** is taken from Strelka's tumour tier-1 base counts, `alt / (ref + alt)`.
If Strelka has no value for a variant, the script uses Mutect's `AF` and then CaVEMan's `PM`.
Each plot lists how many VAFs came from each caller. Use `--vaf-caller` to change which caller is tried first.

## Requirements

- Python ≥ 3.7
- `matplotlib` (which brings in `numpy`)
- `isabl_cli`, already configured for your Isabl instance
- Read access to the reference FASTA and its `.fai` index. By default the script uses the
  path in the VCF's `##reference=` line. Use `--reference` to give a different path.

## Usage

```bash
# ids.txt: one system id per line; blank lines and "# comments" are ignored
python isabl_snv_plots.py ids.txt my_plots --dry-run   # only find the VCFs
python isabl_snv_plots.py ids.txt my_plots             # make the plots
```

Useful options (see `--help` for all):

| option | meaning |
| --- | --- |
| `--min-callers {2,3}` | caller threshold for "high confidence" (default 2) |
| `--vaf-caller` | caller whose VAF is tried first (default `strelka`) |
| `--pick-latest` | if several SUCCEEDED analyses match an id, use the highest pk |
| `--app-version` | only consider this `ANNOT_SNVS` version, e.g. `3.0.0` |
| `--reference` | FASTA to use instead of the one in the VCF header |
| `--overwrite` | redo ids whose plots already exist |

## Safety

- The VCFs and the reference FASTA are opened read-only, and nothing is written outside `outdir`.
- Ids are validated before anything runs (no `/`, `..`, etc.).
- Existing outputs are never overwritten without `--overwrite`. Files are written to a
  temporary name and then renamed, so a killed job never leaves half-written plots.
- If an id has more than one SUCCEEDED analysis, that id fails unless `--pick-latest` is given.
- Every REF base is checked against the FASTA. If more than 1% of variants disagree or have no
  context, the id fails, because that usually means the wrong genome build.
- One failing id doesn't stop the batch. The exit code is 1 if any id failed.
