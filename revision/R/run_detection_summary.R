#!/usr/bin/env Rscript
# Builds the detection summary tables.
#
# Usage:
#   Rscript revision/R/run_detection_summary.R <smrf_root> <gemma_dir> <settings_dir> <out_dir>
#
#   smrf_root    folder holding maize/<scenario>/rep_XXX/ per-replicate SMRF outputs
#   gemma_dir    folder with <prefix>__hits_p1e-3.tsv and <prefix>__n_snps.tsv files
#   settings_dir manuscript_pipeline/simulation_settings
#   out_dir      where the CSV tables are written
#   config       optional scenario table (default revision/config/maize_scenarios.csv)
#
# Scenarios without a null row get no null calibration. Scenarios where the permutation
# test was not run on every replicate (cassava: replicate 1 only) get the FI-only rates
# and no rates that condition on a significant test.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 4)
smrf_root <- args[1]; gemma_dir <- args[2]; settings_dir <- args[3]; out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "detection_metrics.R"))
cfg_file <- if (length(args) >= 5) args[5] else file.path(here, "..", "config", "maize_scenarios.csv")
cfg <- fread(cfg_file, na.strings = "")
tag <- sub("_scenarios$", "", tools::file_path_sans_ext(basename(cfg_file)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

alpha <- 0.05
window <- 1e6

# Null FI, used to calibrate the localization metric
has_null <- "null" %in% cfg$scenario
null_smrf <- if (has_null) read_smrf_scenario(file.path(smrf_root, cfg[scenario == "null", smrf_dir])) else NULL

summ <- list(); per_rep <- list(); per_qtn <- list()

for (i in seq_len(nrow(cfg))) {
  s <- cfg$scenario[i]
  message("Scenario: ", s)
  qtns <- read_qtns(cfg$qtn_files[i], settings_dir, cfg$qtn_trait[i])
  sm <- if (s == "null") null_smrf else read_smrf_scenario(file.path(smrf_root, cfg$smrf_dir[i]))
  gm <- read_gemma_scenario(gemma_dir, cfg$gemma_prefix[i], alpha)

  # ---- SMRF
  has_test <- length(sm$reps) > 0 && all(sm$reps %in% sm$perm$rep)
  reps <- if (has_test) sort(sm$perm$rep) else sm$reps
  sig_reps <- sm$perm[p_emp <= alpha, rep]
  fi_hits <- sm$fi[, .(rep, snp = SNP, chr, pos)]
  o_all <- qtn_outcomes(reps, fi_hits, qtns, window)           # FI > 0, ignoring the test
  o_all[, global_sig := rep %in% sig_reps]
  n <- length(reps)

  rows <- if (has_test) list(rate_row(length(sig_reps), n, "global test significant", "SMRF")) else
    list(data.table(method = "SMRF", metric = sprintf("global test run on %d of %d replicates only", nrow(sm$perm), n),
                    successes = sum(sm$perm$p_emp <= alpha), n = nrow(sm$perm), rate = NA, ci_lower = NA, ci_upper = NA))
  if (nrow(qtns) && !has_test) {
    nq <- nrow(qtns)
    rows <- c(rows, list(
      rate_row(sum(o_all$n_exact > 0), n, "any QTN with FI > 0 (no test)", "SMRF"),
      rate_row(sum(o_all$n_window > 0), n, "FI > 0 within 1 Mb of any QTN (no test)", "SMRF"),
      rate_row(sum(o_all$n_exact), n * nq, "per-QTN: FI > 0 (no test)", "SMRF"),
      rate_row(sum(o_all$n_window), n * nq, "per-QTN: FI > 0 within 1 Mb (no test)", "SMRF")
    ))
  }
  if (nrow(qtns) && has_test && has_null) {
    # Null-calibrated threshold: 95th percentile of the window-max FI at the
    # same QTN positions across null replicates
    null_w <- window_max_fi(null_smrf$fi, qtns, sort(null_smrf$perm$rep), window)
    thr <- null_w[, .(threshold = as.numeric(quantile(max_fi, 0.95, type = 7)),
                      chance_fi_pos = mean(max_fi > 0)), by = snp]
    w <- window_max_fi(sm$fi, qtns, reps, window)
    w <- merge(w, thr, by = "snp")
    w[, calibrated := max_fi > threshold]
    w[, global_sig := rep %in% sig_reps]
    per_qtn[[s]] <- cbind(scenario = s, w)

    cal <- w[, .(n_cal = sum(calibrated & global_sig)), by = rep]
    o_all <- merge(o_all, cal, by = "rep", all.x = TRUE)

    nq <- nrow(qtns)
    rows <- c(rows, list(
      rate_row(sum(o_all$n_exact > 0), n, "any QTN with FI > 0 (no test)", "SMRF"),
      rate_row(sum(o_all$global_sig & o_all$n_exact > 0), n, "significant and any QTN with FI > 0", "SMRF"),
      rate_row(sum(o_all$global_sig & o_all$n_window > 0), n, "significant and FI > 0 within 1 Mb of any QTN", "SMRF"),
      rate_row(sum(o_all$n_cal > 0), n, "significant and window FI above null 95th percentile", "SMRF"),
      rate_row(sum(o_all$n_exact * o_all$global_sig), n * nq, "per-QTN: significant and FI > 0", "SMRF"),
      rate_row(sum(o_all$n_window * o_all$global_sig), n * nq, "per-QTN: significant and FI > 0 within 1 Mb", "SMRF"),
      rate_row(sum(o_all$n_cal), n * nq, "per-QTN: significant and window FI above null 95th percentile", "SMRF"),
      data.table(method = "SMRF", metric = "chance: null reps with FI > 0 within 1 Mb of a QTN (mean over QTNs)",
                 successes = NA, n = nrow(null_w) , rate = mean(thr$chance_fi_pos), ci_lower = NA, ci_upper = NA)
    ))
  }
  o_all[, method := "SMRF"]

  # ---- LMM (GEMMA, Bonferroni)
  greps <- sort(gm$reps)
  og <- qtn_outcomes(greps, gm$sig, qtns, window)
  og[, method := "LMM"]
  ng <- length(greps)
  rows <- c(rows, list(rate_row(sum(og$any_marker), ng, "any Bonferroni-significant SNP", "LMM")))
  if (nrow(qtns)) {
    nq <- nrow(qtns)
    rows <- c(rows, list(
      rate_row(sum(og$n_exact > 0), ng, "any QTN significant", "LMM"),
      rate_row(sum(og$n_window > 0), ng, "significant SNP within 1 Mb of any QTN", "LMM"),
      rate_row(sum(og$n_exact), ng * nq, "per-QTN: QTN significant", "LMM"),
      rate_row(sum(og$n_window), ng * nq, "per-QTN: significant SNP within 1 Mb", "LMM")
    ))
  }
  summ[[s]] <- cbind(scenario = s, rbindlist(rows, fill = TRUE))
  per_rep[[s]] <- cbind(scenario = s, rbindlist(list(o_all, og), fill = TRUE))
}

summary_dt <- rbindlist(summ, fill = TRUE)
fwrite(summary_dt, file.path(out_dir, paste0(tag, "_detection_summary.csv")))
fwrite(rbindlist(per_rep, fill = TRUE), file.path(out_dir, paste0(tag, "_detection_per_rep.csv")))
if (length(per_qtn)) fwrite(rbindlist(per_qtn, fill = TRUE), file.path(out_dir, paste0(tag, "_window_fi_per_qtn.csv")))
message("Done: ", out_dir)
