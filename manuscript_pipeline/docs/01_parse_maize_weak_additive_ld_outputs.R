## ============================================================
## Parse PLINK LD output for maize weak additive
## Create marker lists by r2 threshold
## ============================================================

root <- "/u/talissa2/smrf_project"
scenario <- "scenario_weak_additive"

ld_dir <- file.path(root, "ld_inputs", scenario)

ld_file <- file.path(ld_dir, "weak_additive_qtn_ld.vcor")

if (!file.exists(ld_file)) {
  stop("Missing LD file: ", ld_file)
}

cat("Using LD file:\n")
cat(ld_file, "\n")

ld <- read.table(
  ld_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("LD raw dimensions:\n")
print(dim(ld))

if (ncol(ld) != 7) {
  stop("Expected 7 columns in PLINK .vcor file, found: ", ncol(ld))
}

colnames(ld) <- c(
  "CHR_A",
  "BP_A",
  "ID_A",
  "CHR_B",
  "BP_B",
  "ID_B",
  "R2"
)

cat("LD columns assigned:\n")
print(colnames(ld))

cat("First lines:\n")
print(head(ld))

qtn_ids <- readLines(file.path(ld_dir, "weak_additive_qtn_ids.txt"))

cat("QTN IDs:\n")
print(qtn_ids)

thresholds <- c(0.1, 0.3, 0.5, 0.7)

summary_list <- list()

for (thr in thresholds) {
  tag <- gsub("\\.", "p", as.character(thr))
  
  idx <- !is.na(ld$R2) & ld$R2 >= thr
  
  keep <- unique(c(
    ld$ID_A[idx],
    ld$ID_B[idx],
    qtn_ids
  ))
  
  keep <- keep[!is.na(keep)]
  
  out_file <- file.path(
    ld_dir,
    paste0("scenario_weak_additive_ld_r2_", tag, "_extract_ids.txt")
  )
  
  writeLines(keep, out_file)
  
  summary_list[[tag]] <- data.frame(
    threshold = thr,
    tag = tag,
    n_markers = length(keep),
    qtns_retained = sum(qtn_ids %in% keep),
    extract_file = out_file,
    stringsAsFactors = FALSE
  )
  
  cat("\n==============================\n")
  cat("threshold:", thr, "\n")
  cat("markers:", length(keep), "\n")
  cat("QTNs retained:", sum(qtn_ids %in% keep), "/", length(qtn_ids), "\n")
  cat("written:", out_file, "\n")
}

summary_df <- do.call(rbind, summary_list)

summary_file <- file.path(ld_dir, "scenario_weak_additive_ld_input_summary.csv")
write.csv(summary_df, summary_file, row.names = FALSE)

cat("\nSummary written:\n")
cat(summary_file, "\n")
print(summary_df)
