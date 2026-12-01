fam_file <- "gemma_runs/cassava/plink/cassava_rare_MAF005_05.fam"

scenario <- "cassava_combined_ADE"
h2_label <- "0.3"

fam <- read.table(fam_file, stringsAsFactors = FALSE)
fam_ids <- fam[, 2]

outdir <- file.path("gemma_runs/cassava/phenotypes", scenario)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

for (rep in 1:100) {
  pheno_file <- file.path(
    "cassava_project/simulation",
    scenario,
    paste0("Simulated_Data_Rep", rep, "_Herit_", h2_label, ".txt")
  )
  
  if (!file.exists(pheno_file)) {
    stop("Missing phenotype file: ", pheno_file)
  }
  
  ph <- read.table(
    pheno_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  id_col <- ph[[1]]
  y <- ph[[2]]
  names(y) <- id_col
  
  y_ordered <- y[fam_ids]
  
  if (any(is.na(y_ordered))) {
    missing_ids <- fam_ids[is.na(y_ordered)]
    stop("Missing phenotype IDs for rep ", rep, ": ",
         paste(head(missing_ids), collapse = ", "))
  }
  
  out_file <- file.path(outdir, sprintf("%s_rep_%03d.phen", scenario, rep))
  
  write.table(
    y_ordered,
    file = out_file,
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}

cat("Done writing GEMMA phenotype files for cassava_combined_ADE\n")
