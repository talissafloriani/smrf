# Revision analyses

Scripts and tables for the simulation summaries. Everything here is computed
from the per-replicate SMRF and GEMMA outputs of the original simulation study (see
`../manuscript_pipeline/`).

## Detection summary (`R/run_detection_summary.R`)

```bash
Rscript revision/R/run_detection_summary.R <smrf_root> <gemma_dir> manuscript_pipeline/simulation_settings revision/output
```

`config/maize_scenarios.csv` maps each maize scenario to its SMRF result folder, GEMMA output and
simulated QTN list. For every scenario the script reports, with exact Clopper-Pearson 95% intervals:

- SMRF: global test rejection rate; QTNs with FI > 0 (with and without a significant test);
  FI > 0 within 1 Mb of a QTN; and a null-calibrated localization metric
- LMM (GEMMA, Bonferroni at alpha = 0.05): any significant SNP; QTN significant; significant SNP within 1 Mb of a QTN

Replicate-level rates count replicates with at least one QTN detected. Per-QTN rates pool
QTN x replicate outcomes.

### Null-calibrated localization

For each QTN, the largest FI within 1 Mb is compared with the 95th percentile of the same
quantity over the 100 null replicates at the same position. A QTN counts as localized only if
the global test is significant and its window FI exceeds that threshold. The "chance" row gives
how often null replicates already have FI > 0 within 1 Mb of each QTN, which is the rate the
uncalibrated metric would report with no signal at all.

Caveat: the null runs used a MAF <= 0.06 marker set (324,940 SNPs). Some signal scenarios used a
different MAF cutoff (see `n`/`p` in each `mrf_summary.csv`), so the null reference is approximate
for those scenarios.

## Figures 6 and 7

`R/plot_composite_figures.R` rebuilds both composite figures in ggplot2 and writes vector PDFs (text stays text) plus 600 dpi PNGs:

```
Rscript revision/R/plot_composite_figures.R <smrf_root> <gemma_dir> manuscript_pipeline/simulation_settings \
    revision/output/maize_detection_summary.csv revision/output/figures [replicate]
```

Panels A to C show one replicate (replicate 1 by default, fixed in advance rather than picked for looks); panel D shows rates over all replicates with exact 95% intervals, including the null-calibrated SMRF rate. Red dotted lines mark the simulated QTNs. Panel C shows only SNPs with p < 1e-3, because the exported GEMMA files keep only those.

## Cassava detection summary

```
Rscript revision/R/run_detection_summary.R <smrf_root> <gemma_dir> manuscript_pipeline/simulation_settings \
    revision/output revision/config/cassava_scenarios.csv
```

The cassava SMRF permutation test was run on replicate 1 of each scenario only, so the cassava table reports FI-only SMRF rates (no conditioning on a significant test). There is no cassava null run on file, so no null-calibrated rate either. The matched-design QTN files are in `manuscript_pipeline/simulation_settings/cassava_MAF005plus/`; GEMMA results are the `MAF005plus_main_20260824` copies.
