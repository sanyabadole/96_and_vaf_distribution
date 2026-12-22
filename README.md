# 96_and_vaf_distribution

Make COSMIC-style SBS96 (trinucleotide) spectra and tumour VAF density plots for
a list of Isabl system ids, using the annotated `ANNOT_SNVS` output.

## What it does

For every system id (tumour target) in the input file:

1. Looks up the `ANNOT_SNVS` analysis in Isabl. It only reads from Isabl and never changes anything there.
2. Reads `<analysis dir>/pass/<id>_vs_<normal>.snvs.output.annot.tsv.gz`, the annotated SNV
   table. It is made after CaVEMan flagging and has one row per variant.
3. Splits the SNVs into an **unfiltered** and a **filtered** set (see below).
4. Writes the plots into `<outdir>/<id>/`.

```
<outdir>/
├── summary.tsv                    one row per id: OK / SKIPPED / FAILED / DRY_RUN
└── <id>/
    ├── <id>.sbs96_unfiltered.png  SBS96 spectrum, unfiltered SNVs
    ├── <id>.sbs96_filtered.png    SBS96 spectrum, filtered SNVs
    ├── <id>.vaf_unfiltered.png    VAF density, unfiltered SNVs
    ├── <id>.vaf_filtered.png      VAF density, filtered SNVs
    └── <id>.sbs96.tsv             the 96 counts of both sets (columns unfiltered, filtered)
```

Plots are PNG by default. Use `--format pdf` for PDFs instead, or `--format both` for both.
Each plot's title shows the input file, the variant set and the VAF column.

No reference FASTA is needed. The trinucleotide context comes from the TSV's `CONTEXT_5` and
`CONTEXT_3` columns, the 5 bases on each side of the variant.

### Which variants are used

| set | definition | plots |
| --- | --- | --- |
| unfiltered | every SNV in the TSV | `sbs96_unfiltered`, `vaf_unfiltered` |
| filtered | `NUMBER_OF_CALLERS` is 3, **or** `NUMBER_OF_CALLERS` is 2 **and** `FLAGS_ALL` is `PASS` | `sbs96_filtered`, `vaf_filtered` |

This is the same rule as the R snippet
`rbind(x[x$NUMBER_OF_CALLERS == 3, ], x[x$NUMBER_OF_CALLERS == 2 & x$FLAGS_ALL == "PASS", ])`.
`NUMBER_OF_CALLERS` counts the callers that **passed** the variant (`PASSED_BY`), not the
callers that called it (`CALLED_BY`). Variants passed by all 3 callers are kept whatever
`FLAGS_ALL` says. Variants passed by only 1 caller are never in the filtered set.

**If a caller is missing:** if a TSV has no calls at all from one caller (`CALLED_BY` never
contains it), no variant can be passed by 3 callers. The filtered set is then just "2 callers
and PASS". The plots say so (`[no caveman calls in this file]`) and `summary.tsv` adds a
`WARNING=no_caveman_calls` note. It usually means that caller didn't run for the sample.

### Where the VAF comes from

By default the VAF is `TARGET_VAF_MEAN`, the mean of the callers' tumour VAFs. Use
`--vaf-column` to choose another column, e.g. `strelka_TARGET_VAF`. SNVs with no value in
that column are left out of the VAF plots but still counted in the SBS96 plots. The plot
title says how many were left out.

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
  `summary.tsv` (`vaf_peaks_unfiltered`, `vaf_peaks_filtered`), so you can scan a whole batch
  without opening every plot.
- **An x-axis fitted to the data.** By default the axis ends just past the 99.5th percentile of
  the VAFs, rounded up to 0.05, and never shorter than 0–0.25 or longer than 0–1. This keeps
  low-purity samples readable. When the axis is cut short, the title says how many SNVs lie beyond it.
  Use `--vaf-xmax 1` for the full 0–1 range, or any number to fix the axis across samples.

### summary.tsv

One row per id with the status, the input TSV and these details:

- `rows`, `snvs`: rows in the TSV, and how many of them are SNVs.
- `unfiltered`, `filtered`: the size of each variant set.
- `no_context`, `not_snv`, `duplicates`: rows that were skipped, and why.
- `vaf_missing`: SNVs with no value in the VAF column.
- `callers`: the callers seen in `CALLED_BY`.
- `vaf_peaks_unfiltered`, `vaf_peaks_filtered`: the labelled peak VAFs.
- a `WARNING` when a caller is missing.

## Battenberg report

`isabl_battenberg_report.py` makes one Battenberg report per tumour id, with the purity, the ploidy,
copy-number stats and the plots. It takes the same ids file and can write into the same output folder.

```bash
python isabl_battenberg_report.py ids.txt my_plots --dry-run   # check the lookup
python isabl_battenberg_report.py ids.txt my_plots             # make the reports
python isabl_battenberg_report.py ids.txt my_plots --overwrite # refresh existing reports
```

For each id, the script takes the newest `BATTENBERG` analysis of any version (REJECTED ones are
skipped; `--app-version 3.0.0` limits it to one version). The analysis status names the report:

| status | report | files read from |
| --- | --- | --- |
| `SUCCEEDED` | `<id>/<id>.battenberg_final.{html,pdf}` | `<analysis dir>/`, the accepted solution |
| `IN_PROGRESS` | `<id>/<id>.battenberg_intermediate.{html,pdf}` | `<analysis dir>/tmpBattenberg/`, the latest attempt |
| anything else | none; the status is written to `battenberg_summary.tsv` | |

Each report has these sections:

- **Stats:** tumour, normal, purity, ploidy, number of segments, fraction of the genome altered
  (FGA), fraction of the genome with LOH, and whole-genome doubling. Purity and ploidy come from
  `<id>_purity_ploidy.txt` (3.0.0) or the `FRAC_GENOME` row of `*_rho_and_psi.txt` (1.4.0). The
  rest come from `<id>_subclones.txt`, using the same definition as the `isabl_apps`
  `fraction_genome_altered` table: autosomes only, clonal state, genome length 3.2e9, LOH = minor
  copy number 0.
- **Genome-wide copy number:** one plot that the script draws from `<id>_subclones.txt`. All
  chromosomes sit side by side, with total and minor copy number per segment and subclonal segments
  shaded. It replaces Battenberg's 23 per-chromosome plots. It needs only `subclones.txt`, so final
  1.4.0 reports get it too, although they have no per-chromosome PNGs.
- **Battenberg's plots:** the distance plot (purity/ploidy fit), and the tumour and germline raw
  data.
- **Footer:** the analysis pk, its version and status, the folder the files came from, and any
  other Battenberg analyses that weren't used.

A plot that can't be found is shown as "not found" and listed in the summary's `missing_plots`.
The HTML report is a single file with the plots embedded. Use `--format html` or `--format pdf`
to write only one of the two formats.

An intermediate report isn't rebuilt by itself after a refit or a force. Rerun with
`--overwrite`. When the analysis finishes, the next run writes the final report. The old
intermediate file stays in the folder.

## Combined tumour fraction estimates

`isabl_tf_estimates.py` puts the purity (tumour fraction) and ploidy of Battenberg, ACE and
PURPLE side by side for each tumour id. It takes the same ids file.

```bash
python isabl_tf_estimates.py ids.txt my_reports --dry-run   # only the TSV, no reports
python isabl_tf_estimates.py ids.txt my_reports             # reports + TSV
python isabl_tf_estimates.py ids.txt my_reports --overwrite # rebuild existing reports
```

For each tool it takes the newest analysis of that tool for the tumour (REJECTED ones are skipped):

| tool | Isabl app | purity and ploidy | plots |
| --- | --- | --- | --- |
| Battenberg | `BATTENBERG` | `<id>_purity_ploidy.txt` (3.0.0) or the `FRAC_GENOME` row of `*_rho_and_psi.txt` (1.4.0) | distance (purity/ploidy fit) |
| ACE | `ACE` | `rho_psi.tsv` once finalised, else the first row of `ace/*_sqmodel.tsv`, as the ACE app reads them | `ace/*_bestFits.png` |
| PURPLE | `PURPLE`, else `PURPLE_UNMATCHED` | `<id>.purple.purity.tsv`: purity, ploidy and the purity/ploidy range (`minPurity`-`maxPurity`, `minPloidy`-`maxPloidy`) | output circos, purity/ploidy range |

Each tool is tagged by the status of its analysis:

- **final:** `SUCCEEDED` (or `FINISHED`), the finalised solution.
- **intermediate:** `IN_PROGRESS`. Battenberg is read from `tmpBattenberg/` and ACE from
  `ace/*_sqmodel.tsv`. PURPLE is read from the newest `purple/purple_<minPurity>_<maxPurity>/` run.
  For a final PURPLE, the report names the run that was finalised.
- **not available:** no analysis, or any other status. **error:** a file was missing or
  unreadable. The reason is shown in the report and in the TSV's `notes` column.

Outputs:

```
<outdir>/
├── tf_estimates.tsv             one row per id: status, purity and ploidy of each tool,
│                                PURPLE range and run, notes (rewritten on every run)
└── <id>/
    └── <id>.tf_estimates.html / .pdf
```

Each report has an estimates table (tool, status, purity, ploidy, PURPLE purity and ploidy range,
notes). A PURPLE fit status other than `NORMAL` (e.g. `NO_TUMOR`) is shown in red. Under the
table, a comparison strip puts each tool's purity and ploidy on a shared axis. Each dot is coloured
by status, and a bar shows the PURPLE range, so disagreement between the tools stands out. Each
plot's title gives that tool's estimate. The PDF has 2 A4 landscape pages:

1. the table, the comparison strip, and the ACE best fits at full width;
2. the PURPLE output circos at full height, with the Battenberg distance and PURPLE purity/ploidy
   range plots stacked beside it.
An id with no usable analysis of any tool gets no report; its `report` column says `NO_DATA`.

## Tumour fraction assessment report

`isabl_tf_assessment.py` makes one complete report per tumour id. It combines everything in the
tumour fraction estimates report with the SNV evidence: the unfiltered and filtered VAF
distributions and SBS96 profiles. It takes the same ids file.

```bash
python isabl_tf_assessment.py ids.txt my_reports --dry-run   # only the TSV, no reports
python isabl_tf_assessment.py ids.txt my_reports             # reports + TSV
python isabl_tf_assessment.py ids.txt my_reports --overwrite # rebuild existing reports
```

Battenberg, ACE and PURPLE are read exactly as in `isabl_tf_estimates.py`. The SNVs are read
exactly as in `isabl_snv_plots.py`: the SUCCEEDED `ANNOT_SNVS` analysis, with the same
unfiltered/filtered sets. The VAF options (`--vaf-column`, `--vaf-xmax`, `--peak-min-frac`, …)
and the lookup options (`--app-version`, `--pick-latest`) work the same way.

Each report has these sections:

- **Tumour fraction estimates:** the estimates table and the comparison strip.
- **SNVs:** the `ANNOT_SNVS` analysis and TSV, and a table per set with the number of SNVs, the
  median VAF, the VAF peaks and **2 x peak**. Then the VAF distributions (unfiltered and filtered,
  side by side) and the SBS96 profiles (unfiltered and filtered).
- **Tumour fraction plots:** each tool's plots, as in the estimates report, plus the Battenberg
  genome-wide copy-number plot right below the ACE best fits. It is the same plot as in the
  Battenberg report, drawn from `<id>_subclones.txt` in the folder the Battenberg estimate came
  from (final or `tmpBattenberg/`). It shows "not found" if that file is missing.
- **Analyses:** the analyses and folders everything was read from.

**Expected VAF lines.** Each VAF plot has a dash-dot line at purity / 2 for every tool that has a
purity. That is the VAF of a clonal heterozygous SNV in a copy-neutral diploid region. If a tool's
purity is right, the clonal VAF peak should sit near its line. In the same way, **2 x peak** is the
purity a peak would imply. Copy-number gains, LOH and subclonal SNVs move peaks away from purity / 2,
so treat it as a sanity check, not an estimate. Use `--no-expected-vaf` to turn the lines off.

The PDF is A4 landscape:

1. the estimates table, the comparison strip, and the unfiltered and filtered VAF distributions;
2. the SNV table and the unfiltered and filtered SBS96 profiles;
3. the ACE best fits, with the Battenberg genome-wide copy number below it (whichever are available);
4. the PURPLE circos, Battenberg distance and PURPLE purity/ploidy range (as in the estimates report).

Outputs:

```
<outdir>/
├── tf_assessment.tsv            one row per id: the tf_estimates.tsv columns, then the
│                                ANNOT_SNVS pk and TSV, SNV counts, median VAF and VAF peaks
│                                per set, notes (rewritten on every run)
└── <id>/
    └── <id>.tf_assessment.html / .pdf
```

The SNV plots are embedded in the report (`--dpi`, default 150). No separate PNGs are written; use
`isabl_snv_plots.py` for those. A problem with the SNVs (no `ANNOT_SNVS` analysis, a bad TSV) is
shown in the report and the TSV's `notes`, and the rest of the report is still written. An id with
neither a usable tool nor usable SNVs gets no report (`NO_DATA`). For `SKIPPED` and `DRY_RUN` ids
the SNV TSV is only looked up, not read, so their SNV columns are `-`.

## Requirements

- Python ≥ 3.7
- `matplotlib` (which brings in `numpy`)
- `isabl_cli`, already configured for your Isabl instance

## Usage

```bash
# ids.txt: one system id per line; blank lines and "# comments" are ignored

# 1. check the Isabl lookup (writes only summary.tsv)
python isabl_snv_plots.py ids.txt my_plots --dry-run

# 2. make the plots
python isabl_snv_plots.py ids.txt my_plots

# 3. redo ids that already have plots (e.g. after changing options)
python isabl_snv_plots.py ids.txt my_plots --overwrite
```

`python isabl_snv_plots.py --help` prints the same options as below.

## All options

### Positional arguments

| argument | description |
| --- | --- |
| `ids_file` | Text file with one Isabl system id (the tumour target of `ANNOT_SNVS`) per line. Blank lines and `#` comments are ignored. Invalid ids stop the run before anything is done. Duplicates are ignored with a warning. |
| `outdir` | Output folder. Created if missing, with one sub-folder per id. |

### VAF

| option | default | description |
| --- | --- | --- |
| `--vaf-column NAME` | `TARGET_VAF_MEAN` | TSV column with the tumour VAF, e.g. `TARGET_VAF_MEAN` (mean of the callers) or `strelka_TARGET_VAF` / `mutect_TARGET_VAF` / `caveman_TARGET_VAF`. SNVs with an empty value are left out of the VAF plots but still counted in the SBS96 plots. |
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

### Run control

| option | default | description |
| --- | --- | --- |
| `--overwrite` | off | Redo ids whose plots already exist in the chosen `--format`. Without it they are SKIPPED. |
| `--dry-run` | off | Only look up the analyses and TSVs. Nothing is written except `summary.tsv`. |
| `-h`, `--help` | | Show the help text and exit. |

### Output format

| option | default | description |
| --- | --- | --- |
| `--format {png,pdf,both}` | `png` | File type of the plots: PNG only, PDF only, or both. |
| `--dpi N` | `200` | Resolution of the PNG files. PDFs are vector graphics, so this doesn't affect them. |

## Safety

- Input files are opened read-only, and nothing is written outside `outdir`.
- Ids are validated before anything runs (no `/`, `..`, etc.).
- Existing outputs are never overwritten without `--overwrite`. Files are written to a
  temporary name and then renamed, so a killed job never leaves half-written plots.
- If an id has more than one SUCCEEDED analysis, that id fails unless `--pick-latest` is given.
- The TSV is checked before anything is plotted. That id fails with a clear message if:
  - a required column is missing;
  - a row has the wrong number of fields (a truncated or corrupt file);
  - `CALLED_BY` contains an unknown caller code;
  - more than 1% of SNVs have no usable trinucleotide context;
  - `CONTEXT_5` appears to include the variant base itself, which would mean the TSV layout changed.
- Duplicate variants (same chromosome, position, REF and ALT) are counted once.
- One failing id doesn't stop the batch. The exit code is 1 if any id failed.
