# 96_and_vaf_distribution

Make COSMIC-style SBS96 (trinucleotide) spectra and tumour VAF density plots for
a list of Isabl system ids, using the merged `ANNOT_SNVS` output.

## What it does

For every system id (tumour target) in the input file:

1. Looks up the `ANNOT_SNVS` analysis in Isabl. It only reads from Isabl and never changes anything there.
2. Reads `<analysis dir>/merged/<id>_vs_<normal>.snvs.pass.flagged.vcf.gz`, the merged
   CaVEMan/Mutect/Strelka SNVs after CaVEMan flagging.
3. Writes the plots into `<outdir>/<id>/`.

```
<outdir>/
├── summary.tsv                       one row per id: OK / SKIPPED / FAILED / DRY_RUN
└── <id>/
    ├── <id>.sbs96_all_pass.png      SBS96 spectrum, all PASS SNVs
    ├── <id>.sbs96_high_conf.png     SBS96 spectrum, high-confidence SNVs
    ├── <id>.sbs96.tsv               the 96 counts of both sets (columns all_pass, high_conf)
    ├── <id>.vaf_all_pass.png        VAF density, all PASS SNVs
    └── <id>.vaf_high_conf.png       VAF density, high-confidence SNVs
```

Plots are PNG by default. Use `--format pdf` for PDFs instead, or `--format both` for both.

Each plot's title shows the input file name and the filter used.

### Which variants are used

| set | definition | used for |
| --- | --- | --- |
| all PASS | `FILTER == PASS` in the flagged VCF | `sbs96_all_pass`, `vaf_all_pass` |
| high confidence | all PASS **and** `PASSED_<caller>` set by ≥ `--min-callers` (default 2) of CaVEMan, Mutect and Strelka | `sbs96_high_conf`, `vaf_high_conf` |

**Why the flagged file.** The `.snvs.pass.vcf.gz` written before flagging still contains
artifacts that CaVEMan flagging removes. On one test sample the counts were:

| file | PASS | PASS + ≥ 2 callers |
| --- | --- | --- |
| `.snvs.pass.vcf.gz` | 41,812 | 7,998 |
| `.snvs.pass.flagged.vcf.gz` | 31,421 | 7,194 |

The flagged file has the same variants as the annotated VCFs and TSVs in `<analysis dir>/pass/`.
If an analysis has no flagged file, that id **fails**. The script never switches to the unflagged
file without being told, so one batch never mixes the two. Use `--unflagged` to read the unflagged file on purpose.

### Where the VAF comes from

By default the VAF is Strelka's tumour tier-1 base counts, `alt / (ref + alt)`. If Strelka has no
value for a variant, the script uses Mutect's `FORMAT/AF` and then CaVEMan's `FORMAT/PM`. Each plot
lists how many VAFs came from each caller.

### What the VAF plots show

- **A density histogram and a smoothed density curve** (Gaussian KDE). The smoothing width is set
  by Silverman's robust rule, which a few high-VAF outliers can't inflate. It is at least 0.005, so
  large samples don't show spikes at VAFs that are simple fractions of the read depth (1/2, 1/3, …).
  Use `--vaf-bandwidth` to set it directly.
- **The median VAF**, shown as a red dashed line.
- **Labelled peaks**, shown as grey dotted lines. A peak is labelled only if it rises at least
  `--peak-min-frac` (default 10%) of the tallest peak above the valleys on either side of it
  (its *prominence*). Small wiggles and bumps in the tail aren't labelled. Lower the value to
  label smaller peaks, or use `--no-peaks` to turn labels off. The peak VAFs are also listed in
  `summary.tsv` (`vaf_peaks_all`, `vaf_peaks_hc`), so you can scan a whole batch without
  opening every plot.
- **An x-axis fitted to the data.** By default the axis ends just past the 99.5th percentile of
  the VAFs, rounded up to 0.05, and never shorter than 0–0.25 or longer than 0–1. This keeps
  low-purity samples readable. When the axis is cut short, the title says how many SNVs lie beyond it.
  Use `--vaf-xmax 1` for the full 0–1 range, or any number to fix the axis across samples.

## Requirements

- Python ≥ 3.7
- `matplotlib` (which brings in `numpy`)
- `isabl_cli`, already configured for your Isabl instance
- Read access to the reference FASTA and its `.fai` index, used for the trinucleotide context.
  Newer `ANNOT_SNVS` VCFs only write `##reference=gr37.fasta` with no folder, so pass `--reference` with the full path.

## Usage

```bash
# ids.txt: one system id per line; blank lines and "# comments" are ignored

# 1. check the Isabl lookup (writes only summary.tsv)
python isabl_snv_plots.py ids.txt my_plots --dry-run

# 2. make the plots
python isabl_snv_plots.py ids.txt my_plots \
    --reference /data1/papaemme/isabl/ref/homo_sapiens/GRCh37d5/genome/gr37.fasta

# 3. redo ids that already have plots (e.g. after changing options)
python isabl_snv_plots.py ids.txt my_plots --reference ... --overwrite
```

`python isabl_snv_plots.py --help` prints the same options as below.

## All options

### Positional arguments

| argument | description |
| --- | --- |
| `ids_file` | Text file with one Isabl system id (the tumour target of `ANNOT_SNVS`) per line. Blank lines and `#` comments are ignored. Invalid ids stop the run before anything is done. Duplicates are ignored with a warning. |
| `outdir` | Output folder. Created if missing, with one sub-folder per id. |

### Input file

| option | default | description |
| --- | --- | --- |
| `--unflagged` | off | Read `merged/*.snvs.pass.vcf.gz` (before CaVEMan flagging) instead of `merged/*.snvs.pass.flagged.vcf.gz`. The unflagged file still contains artifacts, so only use this on purpose. |

### Variant selection

| option | default | description |
| --- | --- | --- |
| `--min-callers {2,3}` | `2` | Threshold for "high confidence": `FILTER` is PASS and `PASSED_<caller>` is set by at least this many of CaVEMan, Mutect and Strelka. Used for the high-confidence SBS96 and VAF plots. |
| `--include-non-pass` | off | Also keep records whose `FILTER` is not PASS, in both the "all" and the high-confidence sets. |

### VAF

| option | default | description |
| --- | --- | --- |
| `--vaf-caller {caveman,mutect,strelka}` | `strelka` | Caller whose tumour VAF is tried first. Strelka: tier-1 `alt/(ref+alt)` counts. Mutect: `FORMAT/AF`. CaVEMan: `FORMAT/PM`. |
| `--vaf-no-fallback` | off | Only use `--vaf-caller`. Variants it has no VAF for are left out of the VAF plots but still counted in the SBS96 plots. |
| `--vaf-bins N` | `50` | Number of histogram bins between 0 and the x-axis limit, drawn behind the density curve. |
| `--vaf-xmax {auto,X}` | `auto` | Right edge of the VAF x-axis: a number in (0, 1], or `auto` = 99.5th percentile of the VAFs + 10%, rounded up to 0.05, between 0.25 and 1. The title shows how many SNVs lie beyond the edge. Use `1` for the full range. |
| `--vaf-bandwidth {auto,X}` | `auto` | Smoothing width of the density curve, in VAF units. `auto` = Silverman's robust rule, at least 0.005. Larger = smoother. |
| `--peak-min-frac F` | `0.1` | Label a density peak only if it rises at least this fraction of the tallest peak above the valleys around it (its prominence). Lower = more peaks labelled. |
| `--no-peaks` | off | Don't mark or label density peaks. |

### Isabl lookup (read-only)

| option | default | description |
| --- | --- | --- |
| `--app-name NAME` | `ANNOT_SNVS` | Isabl application name to look for. |
| `--app-version V` | any | Only use analyses of this application version, e.g. `3.0.0`. |
| `--pick-latest` | off | If several SUCCEEDED analyses match an id, use the one with the highest pk instead of failing that id. |

### Reference genome

| option | default | description |
| --- | --- | --- |
| `--reference FASTA` | from VCF header | Indexed FASTA (needs a `.fai` next to it) used for the trinucleotide context. If not given, the script uses the `##reference=` path in the VCF header, which must then be an absolute path. |
| `--max-ref-mismatch F` | `0.01` | Fail an id if more than this fraction of variants have a REF base that disagrees with the FASTA, or have no context in it. This catches the wrong genome build. |

### Run control

| option | default | description |
| --- | --- | --- |
| `--overwrite` | off | Redo ids whose plots already exist in the chosen `--format`. Without it they are SKIPPED. |
| `--dry-run` | off | Only look up the analyses and VCFs. Nothing is written except `summary.tsv`. |
| `-h`, `--help` | | Show the help text and exit. |

### Output format

| option | default | description |
| --- | --- | --- |
| `--format {png,pdf,both}` | `png` | File type of the plots: PNG only, PDF only, or both. |
| `--dpi N` | `200` | Resolution of the PNG files. PDFs are vector graphics, so this doesn't affect them. |

## Safety

- The VCFs and the reference FASTA are opened read-only, and nothing is written outside `outdir`.
- Ids are validated before anything runs (no `/`, `..`, etc.).
- Existing outputs are never overwritten without `--overwrite`. Files are written to a
  temporary name and then renamed, so a killed job never leaves half-written plots.
- If an id has more than one SUCCEEDED analysis, that id fails unless `--pick-latest` is given.
- If the flagged VCF is missing, that id fails instead of silently using the unflagged one.
- Every REF base is checked against the FASTA. If more than 1% of variants disagree or have no
  context, the id fails, because that usually means the wrong genome build.
- One failing id doesn't stop the batch. The exit code is 1 if any id failed.
