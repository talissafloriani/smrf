# Detection metrics for the SMRF simulation study
#
# Computes, per scenario and replicate, the SMRF and LMM detection outcomes used
# in the manuscript, adds Clopper-Pearson 95% intervals to every rate
#, and adds null-calibrated localization metrics
#.
#
# Inputs (paths set in run_detection_summary.R):
#   - per-replicate SMRF folders with perm_summary.csv and
#     feature_importance_nonzero.csv (SNPs with FI > 0)
#   - GEMMA hits (p_wald < 1e-3) and number of SNPs tested per replicate
#   - simplePHENOTYPES *_Selected_QTNs.txt files

suppressPackageStartupMessages(library(data.table))

# ---------------------------------------------------------------- helpers

# Exact (Clopper-Pearson) 95% interval for a binomial proportion
cp_ci <- function(x, n, level = 0.95) {
  a <- (1 - level) / 2
  lo <- ifelse(x == 0, 0, qbeta(a, x, n - x + 1))
  hi <- ifelse(x == n, 1, qbeta(1 - a, x + 1, n - x))
  list(lower = lo, upper = hi)
}

# Marker IDs are coded S<chr>_<pos>
parse_snp <- function(snp) {
  m <- regmatches(snp, regexec("^S([0-9]+)_([0-9]+)$", snp))
  data.table(
    chr = as.integer(vapply(m, function(z) if (length(z) == 3) z[2] else NA_character_, "")),
    pos = as.numeric(vapply(m, function(z) if (length(z) == 3) z[3] else NA_character_, ""))
  )
}

rep_from_name <- function(x) {
  as.integer(sub(".*[Rr]ep_?0*([0-9]+).*", "\\1", x))
}

# ---------------------------------------------------------------- QTNs

read_qtns <- function(files, settings_dir, trait = NA) {
  if (is.na(files) || !nzchar(files)) return(data.table())
  out <- rbindlist(lapply(strsplit(files, ";")[[1]], function(f) {
    q <- fread(file.path(settings_dir, f))
    if ("effect" %in% names(q)) setnames(q, "effect", "effect_size")
    q[, effect := sub("_Selected_QTNs.txt$", "", basename(f))]
    if ("trait" %in% names(q) && !is.na(trait) && nzchar(trait)) { tr <- trait; q <- q[q$trait == tr] }
    if (!"QTN" %in% names(q)) q[, QTN := .I]
    q[, .(snp, chr = as.integer(chr), pos = as.numeric(pos), effect, qtn_group = paste(effect, QTN))]
  }), fill = TRUE)
  unique(out, by = "snp")
}

# ---------------------------------------------------------------- SMRF

read_smrf_scenario <- function(dir) {
  reps <- list.dirs(dir, recursive = FALSE)
  reps <- reps[grepl("rep_[0-9]+$", reps)]
  perm <- rbindlist(lapply(reps, function(r) {
    f <- file.path(r, "perm_summary.csv")
    if (!file.exists(f)) return(NULL)
    p <- fread(f)
    data.table(rep = rep_from_name(basename(r)), T_obs = p$T_obs[1], p_emp = p$p_emp[1], B = p$B[1])
  }))
  fi <- rbindlist(lapply(reps, function(r) {
    f <- file.path(r, "feature_importance_nonzero.csv")
    if (!file.exists(f)) return(NULL)
    x <- fread(f)
    # maize files: SNP, Importance (share of splits); cassava files: marker, importance (split count)
    if (!"SNP" %in% names(x)) setnames(x, c("marker", "importance"), c("SNP", "Importance"))
    x <- x[, .(SNP, Importance)]
    if (!nrow(x)) return(NULL)
    x[, rep := rep_from_name(basename(r))]
    x
  }))
  if (nrow(fi)) fi <- cbind(fi, parse_snp(fi$SNP))
  # Replicates with a finished SMRF fit, whether or not the permutation test was run
  done <- reps[file.exists(file.path(reps, "mrf_summary.csv")) |
                 file.exists(file.path(reps, "feature_importance_nonzero.csv"))]
  list(perm = perm, fi = fi, reps = sort(rep_from_name(basename(done))))
}

# ---------------------------------------------------------------- GEMMA

read_gemma_scenario <- function(gemma_dir, prefix, alpha = 0.05) {
  hits <- fread(file.path(gemma_dir, paste0(prefix, "__hits_p1e-3.tsv")))
  nsnp <- fread(file.path(gemma_dir, paste0(prefix, "__n_snps.tsv")))
  keep <- !grepl("_manual|_test", nsnp$file)
  nsnp <- nsnp[keep]
  nsnp[, rep := rep_from_name(file)]
  hits <- hits[file %in% nsnp$file]
  hits[, rep := rep_from_name(file)]
  hits <- merge(hits, nsnp[, .(rep, n_snps_tested)], by = "rep")
  hits[, bonf := p_wald < alpha / n_snps_tested]
  list(reps = nsnp$rep, sig = hits[bonf == TRUE, .(rep, snp = rs, chr = as.integer(chr), pos = as.numeric(ps), p_wald)])
}

# ---------------------------------------------------------------- per-rep outcomes

# For each replicate: does any marker in `hits` (data.table rep/snp/chr/pos)
# match a QTN exactly, or fall within +/- window bp of a QTN?
qtn_outcomes <- function(reps, hits, qtns, window = 1e6) {
  rbindlist(lapply(reps, function(r) {
    h <- hits[rep == r]
    if (!nrow(qtns)) {
      return(data.table(rep = r, any_marker = nrow(h) > 0, n_exact = 0L, n_window = 0L,
                        n_qtn = 0L, n_markers = nrow(h), n_markers_far = nrow(h)))
    }
    exact <- qtns$snp %in% h$snp
    win <- vapply(seq_len(nrow(qtns)), function(i) {
      any(h$chr == qtns$chr[i] & abs(h$pos - qtns$pos[i]) <= window)
    }, logical(1))
    near_any <- if (nrow(h)) vapply(seq_len(nrow(h)), function(k) {
      any(qtns$chr == h$chr[k] & abs(qtns$pos - h$pos[k]) <= window)
    }, logical(1)) else logical(0)
    data.table(rep = r, any_marker = nrow(h) > 0, n_exact = sum(exact), n_window = sum(win),
               n_qtn = nrow(qtns), n_markers = nrow(h), n_markers_far = sum(!near_any))
  }))
}

# Largest FI within +/- window of each QTN, per replicate
window_max_fi <- function(fi, qtns, reps, window = 1e6) {
  rbindlist(lapply(reps, function(r) {
    f <- fi[rep == r]
    rbindlist(lapply(seq_len(nrow(qtns)), function(i) {
      w <- f[chr == qtns$chr[i] & abs(pos - qtns$pos[i]) <= window]
      data.table(rep = r, snp = qtns$snp[i], chr = qtns$chr[i], pos = qtns$pos[i],
                 max_fi = if (nrow(w)) max(w$Importance) else 0,
                 n_fi_pos = nrow(w))
    }))
  }))
}

# ---------------------------------------------------------------- summaries

rate_row <- function(x, n, metric, method) {
  ci <- cp_ci(x, n)
  data.table(method = method, metric = metric, successes = x, n = n,
             rate = x / n, ci_lower = ci$lower, ci_upper = ci$upper)
}
