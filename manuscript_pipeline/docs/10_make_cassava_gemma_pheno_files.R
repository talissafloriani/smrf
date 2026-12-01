fam_file <- "gemma_runs/cassava/plink/cassava_rare_MAF005_05.fam"

scenarios <- data.frame(
  scenario = c(
    "cassava_strong_additive",
    "cassava_weak_additive",
    "cassava_strong_dominance",
    "cassava_weak_dominance",
    "cassava_epistasis"
  ),
  h2_label = c("0.99", "0.1", "0.99", "0.1", "0.6"),
  stringsAsFactors = FALSE
)

fam <- read.table(fam_file, stringsAsFactors = FALSE)
fam_ids <- fam[, 2]

out_root <- "gemma_runs/cassava/phenotypes"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios$scenario[i]
  h2 <- scenarios$h2_label[i]
  
  cat("Processing", sc, "\n")
  
  outdir <- file.path(out_root, sc)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  for (rep in 1:100) {
    pheno_file <- file.path(
      "cassava_project/simulation",
      sc,
      paste0("Simulated_Data_Rep", rep, "_Herit_", h2, ".txt")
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
      stop("Missing phenotype IDs for ", sc, " rep ", rep, ": ",
           paste(head(missing_ids), collapse = ", "))
    }
    
    out_file <- file.path(outdir, sprintf("%s_rep_%03d.phen", sc, rep))
    write.table(
      y_ordered,
      file = out_file,
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE
    )
  }
}

cat("All GEMMA phenotype files written successfully.\n")
