## ============================================================
## GEMMA phenotype files for maize weak additive
## Uses row order if IDs do not match FAM IDs
## ============================================================

root <- "/u/talissa2/smrf_project"
scenario <- "scenario_weak_additive"

fam_file <- file.path(root, "simulation/new_scenarios", scenario, "Ames_panel.fam")
sim_dir <- file.path(root, "simulation/new_scenarios", scenario)
outdir <- file.path(root, "gemma_runs", scenario, "phenotypes")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

fam <- read.table(fam_file, stringsAsFactors = FALSE)
fam_ids <- fam[[2]]

cat("FAM samples:", length(fam_ids), "\n")

pheno_files <- list.files(
  sim_dir,
  pattern = "Simulated_Data_Rep.*Herit.*txt$",
  full.names = TRUE
)

if (length(pheno_files) == 0) {
  stop("No simulated phenotype files found in: ", sim_dir)
}

get_rep <- function(x) {
  b <- basename(x)
  as.integer(sub(".*Rep_?0*([0-9]+).*", "\\1", b))
}

reps <- get_rep(pheno_files)
pheno_files <- pheno_files[order(reps)]
reps <- reps[order(reps)]

cat("Phenotype files found:", length(pheno_files), "\n")

for (i in seq_along(pheno_files)) {
  f <- pheno_files[i]
  rep_id <- reps[i]

  ph <- read.table(
    f,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  id_col <- colnames(ph)[1]
  trait_col <- colnames(ph)[ncol(ph)]

  ph_ids <- as.character(ph[[id_col]])
  y <- ph[[trait_col]]

  if (length(y) != length(fam_ids)) {
    stop(
      "Phenotype length does not match FAM length for file: ", f,
      "\nN pheno: ", length(y),
      "\nN fam: ", length(fam_ids)
    )
  }

  m <- match(fam_ids, ph_ids)

  if (all(!is.na(m))) {
    cat("Rep", rep_id, ": using ID match\n")
    y_ordered <- y[m]
  } else {
    cat("Rep", rep_id, ": IDs do not match FAM; using row order\n")
    y_ordered <- y
  }

  out_file <- file.path(
    outdir,
    sprintf("%s_rep_%03d.phen", scenario, rep_id)
  )

  write.table(
    y_ordered,
    file = out_file,
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}

cat("\nWritten phenotype files to:\n")
cat(outdir, "\n")
cat("N .phen files:", length(list.files(outdir, pattern = "\\.phen$")), "\n")
