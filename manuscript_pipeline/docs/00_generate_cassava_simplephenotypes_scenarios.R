#!/usr/bin/env Rscript

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(simplePHENOTYPES)
})

project_root <- path.expand("~/smrf_project")

geno_file <- file.path(
  project_root,
  "cassava_project/data/cassava_Iragaba_rare_MAF005_05_hapmap_iupac.txt"
)

base_out <- file.path(
  project_root,
  "cassava_project/simulation"
)

dir.create(base_out, recursive = TRUE, showWarnings = FALSE)

cat("Reading cassava genotype file:\n")
cat(geno_file, "\n\n")

geno <- read.table(
  geno_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

cat("Genotype dimensions:\n")
print(dim(geno))

cat("\nFirst 12 columns:\n")
print(colnames(geno)[1:12])

cat("\nChecking heterozygote codes in genotype matrix...\n")
G <- as.matrix(geno[, 12:ncol(geno)])
het_codes <- c("R", "Y", "S", "W", "K", "M")

cat("Total heterozygote cells:", sum(G %in% het_codes, na.rm = TRUE), "\n")
cat("Markers with heterozygotes:", sum(apply(G, 1, function(z) any(z %in% het_codes))), "\n")
cat("Samples with heterozygotes:", sum(apply(G, 2, function(z) any(z %in% het_codes))), "\n\n")

common_constraints <- list(
  maf_above = 0.005,
  maf_below = 0.05,
  hets = "include"
)

run_scenario <- function(name, args_list) {
  out_dir <- file.path(base_out, name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  console_log <- file.path(out_dir, paste0(name, "_console.log"))
  status_file <- file.path(out_dir, "SCENARIO_STATUS.txt")
  
  cat("\n========================================\n")
  cat("Running scenario:", name, "\n")
  cat("Output:", out_dir, "\n")
  cat("Console log:", console_log, "\n")
  cat("========================================\n")
  
  sink(console_log, split = TRUE)
  on.exit(sink(), add = TRUE)
  
  cat("Scenario:", name, "\n")
  cat("Started:", as.character(Sys.time()), "\n")
  cat("Output:", out_dir, "\n\n")
  
  full_args <- c(
    list(
      geno_obj = geno,
      seed = args_list$seed,
      h2 = args_list$h2,
      rep = 100,
      model = args_list$model,
      to_r = TRUE,
      remove_QTN = FALSE,
      constraints = common_constraints,
      output_format = "multi-file",
      quiet = FALSE,
      home_dir = out_dir
    ),
    args_list$params
  )
  
  tryCatch({
    do.call(create_phenotypes, full_args)
    
    cat("\nCompleted:", as.character(Sys.time()), "\n")
    writeLines(
      c(
        paste("scenario:", name),
        "status: completed",
        paste("completed:", as.character(Sys.time()))
      ),
      status_file
    )
  }, error = function(e) {
    cat("\nERROR:\n")
    cat(conditionMessage(e), "\n")
    writeLines(
      c(
        paste("scenario:", name),
        "status: failed",
        paste("error:", conditionMessage(e)),
        paste("failed:", as.character(Sys.time()))
      ),
      status_file
    )
    stop(e)
  })
  
  sink()
}

scenarios <- list(
  cassava_strong_additive = list(
    seed = 51001,
    model = "A",
    h2 = 0.99,
    params = list(
      add_effect = 0.80,
      add_QTN_num = 2,
      big_add_QTN_effect = 1.00
    )
  ),
  
  cassava_weak_additive = list(
    seed = 51002,
    model = "A",
    h2 = 0.10,
    params = list(
      add_effect = 0.10,
      add_QTN_num = 2,
      big_add_QTN_effect = 0.20
    )
  ),
  
  cassava_strong_dominance = list(
    seed = 51003,
    model = "D",
    h2 = 0.99,
    params = list(
      dom_effect = 0.80,
      dom_QTN_num = 2
    )
  ),
  
  cassava_weak_dominance = list(
    seed = 51004,
    model = "D",
    h2 = 0.10,
    params = list(
      dom_effect = 0.10,
      dom_QTN_num = 2
    )
  ),
  
  cassava_epistasis = list(
    seed = 51005,
    model = "E",
    h2 = 0.60,
    params = list(
      epi_effect = 0.25,
      epi_QTN_num = 8,
      epi_interaction = 2
    )
  ),
  
  cassava_combined_ADE = list(
    seed = 51006,
    model = "ADE",
    h2 = 0.30,
    params = list(
      add_effect = 0.20,
      add_QTN_num = 2,
      dom_effect = 0.20,
      dom_QTN_num = 2,
      epi_effect = 0.15,
      epi_QTN_num = 2,
      epi_interaction = 2
    )
  )
)

for (nm in names(scenarios)) {
  run_scenario(nm, scenarios[[nm]])
}

cat("\nAll cassava scenarios completed.\n")
