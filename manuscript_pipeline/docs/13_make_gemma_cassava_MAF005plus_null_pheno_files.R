.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
})

root_dir <- "/u/talissa2/smrf_project"

scenario <- "cassava_MAF005plus_null_no_QTN"

sim_dir <- file.path(
  root_dir,
  "cassava_project",
  "simulation",
  scenario
)

out_dir <- file.path(
  root_dir,
  "gemma_runs",
  "cassava",
  "phenotypes_MAF005plus_null",
  scenario
)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fam_file <- file.path(
  root_dir,
  "gemma_runs",
  "cassava",
  "plink_MAF005plus",
  "cassava_Iragaba_MAF005plus_missing50.fam"
)

if (!file.exists(fam_file)) stop("Missing FAM file: ", fam_file)

fam <- fread(fam_file, header = FALSE)
fam_ids <- fam$V2

cat("Scenario:", scenario, "\n")
cat("N FAM IDs:", length(fam_ids), "\n")
cat("Output:", out_dir, "\n")

for (rep_id in 1:100) {
  pheno_file <- file.path(
    sim_dir,
    sprintf("Simulated_Data_Rep%03d_Herit_0.txt", rep_id)
  )

  if (!file.exists(pheno_file)) {
    stop("Missing phenotype file: ", pheno_file)
  }

  ph <- fread(pheno_file)
  if (!all(c("Taxa", "Trait") %in% names(ph))) {
    stop("Phenotype must have Taxa and Trait columns: ", pheno_file)
  }

  ph <- as.data.frame(ph)
  rownames(ph) <- ph$Taxa

  if (!all(fam_ids %in% rownames(ph))) {
    missing_ids <- fam_ids[!fam_ids %in% rownames(ph)]
    stop("Some FAM IDs missing in phenotype rep ", rep_id, ". First missing: ", missing_ids[1])
  }

  y <- ph[fam_ids, "Trait"]
  y <- as.numeric(y)

  if (any(!is.finite(y))) {
    stop("Non-finite phenotype values in rep ", rep_id)
  }

  outfile <- file.path(
    out_dir,
    sprintf("%s_rep_%03d.phen", scenario, rep_id)
  )

  write.table(
    data.frame(y = y),
    file = outfile,
    quote = FALSE,
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE
  )
}

cat("Phenotype files written:", length(list.files(out_dir, pattern = "\\.phen$")), "\n")
