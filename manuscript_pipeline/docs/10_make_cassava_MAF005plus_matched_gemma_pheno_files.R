root <- "/u/talissa2/smrf_project"

scenarios <- c(
  "cassava_MAF005plus_matched_strong_additive",
  "cassava_MAF005plus_matched_weak_additive",
  "cassava_MAF005plus_matched_strong_dominance",
  "cassava_MAF005plus_matched_weak_dominance",
  "cassava_MAF005plus_matched_epistasis"
)

h2 <- c(
  cassava_MAF005plus_matched_strong_additive = "0.99",
  cassava_MAF005plus_matched_weak_additive = "0.1",
  cassava_MAF005plus_matched_strong_dominance = "0.9",
  cassava_MAF005plus_matched_weak_dominance = "0.1",
  cassava_MAF005plus_matched_epistasis = "0.6"
)

fam <- read.table(
  file.path(root, "gemma_runs/cassava/plink_MAF005plus/cassava_Iragaba_MAF005plus_missing50.fam"),
  stringsAsFactors = FALSE
)

for (sc in scenarios) {
  outdir <- file.path(root, "gemma_runs/cassava/phenotypes_MAF005plus_matched", sc)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  for (rep_id in 1:100) {
    pheno_file <- file.path(
      root,
      "cassava_project/simulation",
      sc,
      sprintf("Simulated_Data_Rep%d_Herit_%s.txt", rep_id, h2[[sc]])
    )

    ph <- read.table(pheno_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

    idx <- match(fam$V2, ph$Taxa)
    if (any(is.na(idx))) {
      stop("Some FAM IDs missing in phenotype for ", sc, " rep ", rep_id)
    }

    y <- ph$Trait1[idx]

    out_file <- file.path(outdir, sprintf("%s_rep_%03d.phen", sc, rep_id))
    write.table(y, file = out_file, quote = FALSE, row.names = FALSE, col.names = FALSE)
  }

  cat("Wrote GEMMA phenotypes for", sc, "\n")
}
