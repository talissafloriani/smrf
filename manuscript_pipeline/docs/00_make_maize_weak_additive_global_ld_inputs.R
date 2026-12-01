## ============================================================
## Maize weak additive GLOBAL LD inputs
## Matches maize strong additive LD logic:
## QTN vs all genome-wide markers
## ============================================================

root <- "/u/talissa2/smrf_project"

scenario <- "scenario_weak_additive"
bim_file <- file.path(root, "simulation/new_scenarios/scenario_weak_additive/Ames_panel.bim")
qtn_file <- file.path(root, "simulation/new_scenarios/scenario_weak_additive/Additive_Selected_QTNs.txt")

outdir <- file.path(root, "ld_inputs/scenario_weak_additive_global")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "snp_lists"), recursive = TRUE, showWarnings = FALSE)

traw_file <- file.path(outdir, "Ames_panel_weak_additive_full.traw")

thresholds <- c(0.1, 0.3, 0.5, 0.7)

cat("Reading BIM:\n", bim_file, "\n")
bim <- read.table(bim_file, stringsAsFactors = FALSE)
colnames(bim) <- c("chr", "snp", "cm", "pos", "a1", "a2")

cat("BIM markers:", nrow(bim), "\n")

cat("Reading QTN file:\n", qtn_file, "\n")
qtn <- read.table(qtn_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

cat("QTN columns:\n")
print(colnames(qtn))

qtn_col <- intersect(c("snp", "SNP", "marker", "Marker", "rs"), colnames(qtn))[1]
if (is.na(qtn_col)) stop("Could not find QTN marker column.")

qtn_ids <- qtn[[qtn_col]]
qtn_ids <- qtn_ids[qtn_ids %in% bim$snp]

cat("QTNs retained in BIM:\n")
print(qtn_ids)

if (length(qtn_ids) == 0) stop("No QTNs matched BIM.")

if (!file.exists(traw_file)) {
  stop("Missing TRAW file: ", traw_file, "\nCreate it with PLINK first.")
}

cat("Reading TRAW header...\n")
con <- file(traw_file, "r")
header <- strsplit(readLines(con, n = 1), "\t")[[1]]
close(con)

sample_cols <- header[-c(1:6)]

cat("Number of genotype sample columns:", length(sample_cols), "\n")

## First pass: get QTN genotype vectors
cat("Finding QTN genotype vectors...\n")

qtn_genos <- list()

con <- file(traw_file, "r")
header_line <- readLines(con, n = 1)

repeat {
  line <- readLines(con, n = 1)
  if (length(line) == 0) break

  x <- strsplit(line, "\t", fixed = TRUE)[[1]]
  snp <- x[2]

  if (snp %in% qtn_ids) {
    g <- suppressWarnings(as.numeric(x[-c(1:6)]))
    qtn_genos[[snp]] <- g
    cat("Found QTN:", snp, "\n")
  }

  if (length(qtn_genos) == length(qtn_ids)) break
}
close(con)

missing_qtn <- setdiff(qtn_ids, names(qtn_genos))
if (length(missing_qtn) > 0) {
  cat("Missing QTN genotypes:\n")
  print(missing_qtn)
  stop("Some QTN genotypes not found in TRAW.")
}

## Second pass: compute LD genome-wide
cat("Computing genome-wide LD...\n")

ld_list <- list()
counter <- 0L

con <- file(traw_file, "r")
header_line <- readLines(con, n = 1)

repeat {
  line <- readLines(con, n = 1)
  if (length(line) == 0) break

  x <- strsplit(line, "\t", fixed = TRUE)[[1]]

  chr2 <- x[1]
  snp2 <- x[2]
  cm2 <- x[3]
  pos2 <- as.numeric(x[4])
  g2 <- suppressWarnings(as.numeric(x[-c(1:6)]))

  for (q in names(qtn_genos)) {
    g1 <- qtn_genos[[q]]
    ok <- !is.na(g1) & !is.na(g2)

    if (sum(ok) < 10 || sd(g1[ok]) == 0 || sd(g2[ok]) == 0) {
      r2 <- NA_real_
    } else {
      r2 <- suppressWarnings(cor(g1[ok], g2[ok])^2)
    }

    if (!is.na(r2) && r2 >= min(thresholds)) {
      qinfo <- bim[bim$snp == q, , drop = FALSE]

      counter <- counter + 1L
      ld_list[[counter]] <- data.frame(
        Locus1 = qinfo$chr[1],
        Position1 = qinfo$pos[1],
        Site1 = NA_integer_,
        Locus2 = chr2,
        Position2 = pos2,
        Site2 = NA_integer_,
        Dist_bp = ifelse(as.character(qinfo$chr[1]) == as.character(chr2),
                         abs(pos2 - qinfo$pos[1]),
                         NA),
        R.2 = r2,
        DPrime = NA_real_,
        pDiseq = NA_real_,
        N = sum(ok),
        QTN = q,
        marker = snp2,
        stringsAsFactors = FALSE
      )
    }
  }
}
close(con)

ld <- do.call(rbind, ld_list)

full_file <- file.path(outdir, "LD_QTN_ALL_r2_ge_0.1_minimum_global_combined.csv")
write.csv(ld, full_file, row.names = FALSE)

cat("Full LD file written:\n")
cat(full_file, "\n")
cat("LD rows with r2 >= 0.1:", nrow(ld), "\n")

summary_list <- list()

for (thr in thresholds) {
  tag <- gsub("\\.", "p", as.character(thr))

  ld_thr <- ld[!is.na(ld$R.2) & ld$R.2 >= thr, , drop = FALSE]
  ld_thr$r2_thr <- thr

  keep <- unique(c(ld_thr$marker, qtn_ids))
  keep <- keep[keep %in% bim$snp]

  ld_out <- file.path(outdir, paste0("LD_QTN_ALL_r2_ge_", thr, "_combined.csv"))
  snp_out <- file.path(outdir, "snp_lists", paste0("extract_r2_", tag, ".txt"))

  write.csv(ld_thr, ld_out, row.names = FALSE)
  writeLines(keep, snp_out)

  summary_list[[tag]] <- data.frame(
    scenario = scenario,
    threshold = thr,
    tag = tag,
    n_ld_rows = nrow(ld_thr),
    n_markers = length(keep),
    qtns_retained = sum(qtn_ids %in% keep),
    ld_file = ld_out,
    snp_list = snp_out,
    stringsAsFactors = FALSE
  )

  cat("\n==============================\n")
  cat("threshold:", thr, "\n")
  cat("LD rows:", nrow(ld_thr), "\n")
  cat("markers kept:", length(keep), "\n")
  cat("QTNs retained:", sum(qtn_ids %in% keep), "/", length(qtn_ids), "\n")
}

summary_df <- do.call(rbind, summary_list)
summary_file <- file.path(outdir, "scenario_weak_additive_global_ld_input_summary.csv")
write.csv(summary_df, summary_file, row.names = FALSE)

cat("\nSummary written:\n")
cat(summary_file, "\n")
print(summary_df)
