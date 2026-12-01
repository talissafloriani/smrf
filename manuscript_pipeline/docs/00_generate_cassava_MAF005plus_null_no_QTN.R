## ============================================================
## CASSAVA MAF005plus NULL SCENARIO -- NO QTN
## ============================================================
## Purpose:
## - Generate 100 cassava null phenotypes under no causal marker effects.
## - This is for SMRF null-setting evaluation requested by Alex:
##   1) use one null trait to build alpha=0.05 permutation threshold
##   2) compute observed SMRF statistic across 100 null traits
##   3) estimate FPR = proportion T_obs >= T_crit
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
})

root_dir <- "/u/talissa2/smrf_project"

scenario <- "cassava_MAF005plus_null_no_QTN"
out_dir <- file.path(root_dir, "cassava_project", "simulation", scenario)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sample_file <- file.path(
  root_dir,
  "cassava_project",
  "data",
  "MAF005plus",
  "cassava_sample_ids_MAF005plus.txt"
)

if (!file.exists(sample_file)) {
  stop("Missing sample file: ", sample_file)
}

ids <- readLines(sample_file)
ids <- ids[nzchar(ids)]

cat("Scenario:", scenario, "\n")
cat("Output:", out_dir, "\n")
cat("N individuals:", length(ids), "\n")

set.seed(860826)

## ------------------------------------------------------------
## Null phenotype:
## no QTN, no marker effects.
## We simulate independent noise phenotypes and standardize each rep.
## ------------------------------------------------------------

nrep <- 100

for (rep_id in seq_len(nrep)) {
  set.seed(860826 + rep_id)

  y <- rnorm(length(ids), mean = 0, sd = 1)
  y <- as.numeric(scale(y))

  pheno <- data.frame(
    Taxa = ids,
    Trait = y,
    stringsAsFactors = FALSE
  )

  outfile <- file.path(
    out_dir,
    sprintf("Simulated_Data_Rep%03d_Herit_0.txt", rep_id)
  )

  write.table(
    pheno,
    file = outfile,
    quote = FALSE,
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE
  )
}

## Empty QTN files for compatibility with downstream scripts
empty_add <- data.frame(
  rep = integer(),
  QTN = integer(),
  snp = character(),
  allele = character(),
  chr = character(),
  pos = integer(),
  cm = numeric(),
  maf = numeric()
)

write.table(
  empty_add,
  file = file.path(out_dir, "Additive_Selected_QTNs.txt"),
  quote = FALSE,
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)

write.table(
  empty_add,
  file = file.path(out_dir, "Dominance_Selected_QTNs.txt"),
  quote = FALSE,
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)

write.table(
  empty_add,
  file = file.path(out_dir, "Epistatic_Selected_QTNs.txt"),
  quote = FALSE,
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)

write.table(
  empty_add,
  file = file.path(out_dir, "Null_Selected_QTNs.txt"),
  quote = FALSE,
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)

log_txt <- c(
  paste0("scenario: ", scenario),
  paste0("replicates: ", nrep),
  paste0("n_individuals: ", length(ids)),
  "genetic_architecture: null_no_QTN",
  "add_QTN_num: 0",
  "dom_QTN_num: 0",
  "epi_QTN_num: 0",
  "heritability_label: 0",
  "phenotype: independent standardized Gaussian noise",
  paste0("created: ", Sys.time())
)

writeLines(log_txt, file.path(out_dir, "Log_Sim.txt"))

cat("\nDone.\n")
cat("Phenotype files written:", length(list.files(out_dir, pattern = '^Simulated_Data_Rep.*Herit_0\\.txt$')), "\n")
cat("Output:", out_dir, "\n")
