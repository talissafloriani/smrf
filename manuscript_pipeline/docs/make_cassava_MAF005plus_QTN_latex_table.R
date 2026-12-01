project_root <- path.expand("~/smrf_project")

scenarios <- list(
  list(
    label = "Strong additive architecture",
    path = "cassava_project/simulation/cassava_MAF005plus_matched_strong_additive/Additive_Selected_QTNs.txt",
    h2 = "0.99",
    type = "standard"
  ),
  list(
    label = "Weak additive architecture",
    path = "cassava_project/simulation/cassava_MAF005plus_matched_weak_additive/Additive_Selected_QTNs.txt",
    h2 = "0.10",
    type = "standard"
  ),
  list(
    label = "Strong dominance architecture",
    path = "cassava_project/simulation/cassava_MAF005plus_matched_strong_dominance/Dominance_Selected_QTNs.txt",
    h2 = "0.90",
    type = "standard"
  ),
  list(
    label = "Weak dominance architecture",
    path = "cassava_project/simulation/cassava_MAF005plus_matched_weak_dominance/Dominance_Selected_QTNs.txt",
    h2 = "0.10",
    type = "standard"
  ),
  list(
    label = "Epistasis architecture",
    path = "cassava_project/simulation/cassava_MAF005plus_matched_epistasis/Epistatic_Selected_QTNs.txt",
    h2 = "0.60",
    type = "epistasis"
  )
)

escape_latex <- function(x) {
  gsub("_", "\\\\_", x, fixed = TRUE)
}

pick_col <- function(df, candidates) {
  cn <- names(df)
  hit <- cn[tolower(cn) %in% tolower(candidates)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

format_maf <- function(x) {
  sprintf("%.4f", as.numeric(x))
}

format_eff <- function(x) {
  sprintf("%.4f", as.numeric(x))
}

read_qtn_file <- function(f) {
  df <- tryCatch(
    read.delim(f, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )

  if (is.null(df) || ncol(df) == 1) {
    df <- read.table(f, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  }

  df
}

make_rows_standard <- function(df, h2) {
  marker_col <- pick_col(df, c("marker", "snp", "SNP", "Marker"))
  maf_col    <- pick_col(df, c("maf", "MAF"))
  eff_col    <- pick_col(df, c("effect", "effect_coefficient", "Effect", "beta", "coef"))

  if (is.na(marker_col)) stop("Marker column not found. Columns are: ", paste(names(df), collapse = ", "))
  if (is.na(maf_col)) stop("MAF column not found. Columns are: ", paste(names(df), collapse = ", "))
  if (is.na(eff_col)) stop("Effect column not found. Columns are: ", paste(names(df), collapse = ", "))

  out <- character(nrow(df))

  for (i in seq_len(nrow(df))) {
    out[i] <- sprintf(
      "QTN %d & %s & %s & %s & %s \\\\",
      i,
      escape_latex(df[[marker_col]][i]),
      format_maf(df[[maf_col]][i]),
      h2,
      format_eff(df[[eff_col]][i])
    )
  }

  out
}

make_rows_epistasis <- function(df, h2) {
  marker_col <- pick_col(df, c("marker", "snp", "SNP", "Marker"))
  maf_col    <- pick_col(df, c("maf", "MAF"))
  eff_col    <- pick_col(df, c("effect", "effect_coefficient", "Effect", "beta", "coef", "epistatic_effect"))

  if (is.na(marker_col)) stop("Marker column not found. Columns are: ", paste(names(df), collapse = ", "))
  if (is.na(maf_col)) stop("MAF column not found. Columns are: ", paste(names(df), collapse = ", "))
  if (is.na(eff_col)) stop("Effect column not found. Columns are: ", paste(names(df), collapse = ", "))

  pair_id <- ceiling(seq_len(nrow(df)) / 2)
  ab_lab <- rep(c("a", "b"), length.out = nrow(df))

  out <- character(nrow(df))

  for (i in seq_len(nrow(df))) {
    out[i] <- sprintf(
      "QTN %d%s & %s & %s & %s & %s \\\\",
      pair_id[i],
      ab_lab[i],
      escape_latex(df[[marker_col]][i]),
      format_maf(df[[maf_col]][i]),
      h2,
      format_eff(df[[eff_col]][i])
    )
  }

  out
}

latex <- c(
"\\begingroup",
"\\footnotesize",
"\\renewcommand{\\arraystretch}{1.12}",
"\\setlength{\\tabcolsep}{5.5pt}",
"",
"\\begin{longtable}{@{}llccc@{}}",
"\\caption{",
"Quantitative trait nucleotides (QTNs) used across cassava MAF005plus simulation scenarios. Rows are grouped by genetic architecture. For the epistasis scenario, each interaction QTN is represented by a pair of SNPs.",
"}",
"\\label{tab:cassava_MAF005plus_simulation_causal_loci}\\\\",
"",
"\\toprule",
"\\textbf{QTN} & \\textbf{Marker} & \\textbf{MAF} & $\\boldsymbol{h^2}$ & \\textbf{Effect coefficient} \\\\",
"\\midrule",
"\\endfirsthead",
"",
"\\toprule",
"\\textbf{QTN} & \\textbf{Marker} & \\textbf{MAF} & $\\boldsymbol{h^2}$ & \\textbf{Effect coefficient} \\\\",
"\\midrule",
"\\endhead",
"",
"\\midrule",
"\\multicolumn{5}{r}{\\textit{Continued on next page}} \\\\",
"\\endfoot",
"",
"\\bottomrule",
"\\multicolumn{5}{@{}p{0.95\\textwidth}@{}}{",
"\\footnotesize \\textit{Note:} MAF denotes minor allele frequency. Labels ``a'' and ``b'' denote the two SNPs forming each simulated epistatic pair. The MAF005plus cassava scenarios were generated using the marker set filtered to retain SNPs with MAF $\\geq 0.005$ and missingness $\\leq 0.50$.",
"} \\\\",
"\\endlastfoot",
""
)

for (sc in scenarios) {
  f <- file.path(project_root, sc$path)
  if (!file.exists(f)) stop("Missing QTN file: ", f)

  df <- read_qtn_file(f)

  latex <- c(
    latex,
    sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", sc$label),
    "\\addlinespace[2pt]"
  )

  if (sc$type == "epistasis") {
    latex <- c(latex, make_rows_epistasis(df, sc$h2))
  } else {
    latex <- c(latex, make_rows_standard(df, sc$h2))
  }

  latex <- c(latex, "", "\\addlinespace[5pt]")
}

latex <- latex[-length(latex)]
latex <- c(latex, "", "\\end{longtable}", "\\endgroup")

out_file <- file.path(project_root, "cassava_MAF005plus_QTN_table_latex.tex")
writeLines(latex, out_file)

cat("Wrote table to:\n")
cat(out_file, "\n\n")
cat(paste(latex, collapse = "\n"))
cat("\n")
