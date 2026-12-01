#!/usr/bin/env Rscript
# Computational cost of SMRF and its permutation test.
#
# Usage:
#   Rscript revision/R/computational_cost.R <runtime_from_logs.tsv> <perm1000 .out log> <output_dir>
#
# runtime_from_logs.tsv  one row per Slurm log: scenario, trees, perm_B, n, SNPs, elapsed minutes
# perm1000 log           the B = 1000 permutation run on maize additive replicate 1, which
#                        timestamps every permutation
# All jobs ran on single Illinois Campus Cluster nodes (4 CPUs requested per task).

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
rt <- fread(args[1], na.strings = "")
log_lines <- readLines(args[2])
out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## Per-permutation time, measured directly
pl <- grep("^Permutation [0-9]+ of [0-9]+ .*Time: ", log_lines, value = TRUE)
tt <- as.POSIXct(sub(".*Time: ([0-9-]+ [0-9:]+).*", "\\1", pl), tz = "UTC")
d <- as.numeric(diff(tt), units = "secs")
d <- d[d < 1000]  # drop the gaps between checkpoint chunks
perm <- data.table(
  item = "One permutation (maize, n = 1,127, 324,940 SNPs, 500 ranger trees, 70/30 split)",
  median = median(d) / 60, min = min(d) / 60, max = max(d) / 60, unit = "minutes", n_obs = length(d),
  total_B1000_hours = as.numeric(difftime(max(tt), min(tt), units = "hours")))

## SMRF fit per replicate (replicates without the permutation test)
fit <- rt[completed_ok == TRUE & !is.na(trees) & !is.na(elapsed_min) & perm_B == 0,
          .(replicates = .N, median_min = median(elapsed_min), min_min = min(elapsed_min),
            max_min = max(elapsed_min)),
          by = .(scenario, n = n_individuals, snps = n_snps, trees)]
fit <- fit[replicates >= 50][order(-snps, scenario)]

## GEMMA per replicate
gemma <- rt[completed_ok == TRUE & grepl("^gemma", log_file) & !is.na(elapsed_min),
            .(replicates = .N, median_min = median(elapsed_min), max_min = max(elapsed_min))]

fwrite(perm, file.path(out_dir, "cost_permutation.csv"))
fwrite(fit, file.path(out_dir, "cost_smrf_fit.csv"))
fwrite(gemma, file.path(out_dir, "cost_gemma.csv"))
print(perm); print(fit); print(gemma)
