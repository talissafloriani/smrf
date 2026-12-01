suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)  # for nearPD
  # library(rrBLUP) # used inside residual_perm_test
})

load("~/Documents/analysis_phd/permuta_data/mrf_inputs.RData")
## ========= USER INPUTS =========
working_dir     <- "~/Documents/analysis_phd/permuta_data"
r_resources_dir <- "~/Documents/analysis_phd/permuta_data"

genotype_file   <- "~/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt"
phenotype_file  <- "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/good_scenario_AMES_panel/Simulated_Data_Rep1_Herit_0.99.txt"
relationship_matrix_file <- "~/Documents/analysis_phd/permuta_data/Ames_Data/Ames_K.rel"

use_ld_filter   <- TRUE
ld_file         <- "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/good_scenario_AMES_panel/LD_QTN_ALL_r2_ge_0.1_combined.csv"
ld_r2_threshold <- 0.1


qtn_id_raw      <- c("S5_191076624", "S9_146152719")

## HapMap columns
snp_col     <- "rs#"
chrom_col   <- "chrom"

## MAF filter
use_maf_filter <- FALSE
maf_threshold  <- 0.0009
max_snps       <- Inf
seed           <- 1

## residual permutation test params
run_residual_perm <- TRUE
perm_B            <- 100
perm_test_frac    <- 0.30
perm_rf_trees     <- 50
perm_seed         <- 123
out_prefix        <- "run_perm"
save_plots        <- TRUE

setwd(working_dir)

## ========= HELPERS =========

norm_ids <- function(x) {
  x <- as.character(x)
  x <- gsub('[\r\n"]', "", x)
  x <- trimws(x)
  x <- gsub(":", ".", x)
  x
}

report_X <- function(tag, X) {
  cat(sprintf("[%s] n=%d  p=%d\n", tag, nrow(X), ncol(X)))
  if (ncol(X) > 0) cat("  Example SNP IDs:", paste(head(colnames(X), 5), collapse=", "), "\n")
}

# IUPAC heterozygotes
iupac_het <- list(
  R=c("A","G"), Y=c("C","T"), S=c("G","C"),
  W=c("A","T"), K=c("G","T"), M=c("A","C")
)

infer_alleles_from_calls <- function(colj) {
  colj <- toupper(trimws(as.character(colj)))
  colj[colj %in% c("", "N", "NA", ".", "-", "--")] <- NA_character_
  
  nuc <- colj[colj %in% c("A","C","G","T")]
  if (length(nuc) == 0) return(c(NA_character_, NA_character_))
  
  tab <- sort(table(nuc), decreasing = TRUE)
  alle <- names(tab)
  
  if (length(alle) < 2) return(c(NA_character_, NA_character_))
  c(alle[1], alle[2])
}

# Convert HapMap calls A/C/G/T + IUPAC + N -> {-1,0,1,NA}
convert_hapmap_calls_to_101 <- function(X_all_raw) {
  missing_codes <- c("", "N", "NN", "NA", ".", "./.", "-", "--")
  
  n_samples <- nrow(X_all_raw)
  n_snps    <- ncol(X_all_raw)
  X <- matrix(NA_integer_, n_samples, n_snps)
  
  for (j in seq_len(n_snps)) {
    colj <- toupper(trimws(as.character(X_all_raw[, j])))
    colj[colj %in% missing_codes] <- NA_character_
    
    alle2 <- infer_alleles_from_calls(colj)
    a1 <- alle2[1]; a2 <- alle2[2]
    if (is.na(a1) || is.na(a2)) next
    
    xj <- rep(NA_integer_, length(colj))
    
    xj[colj == a1] <-  1L
    xj[colj == a2] <- -1L
    
    for (code in names(iupac_het)) {
      if (setequal(iupac_het[[code]], c(a1, a2))) {
        xj[colj == code] <- 0L
      }
    }
    
    X[, j] <- xj
  }
  
  X
}

read_lower_triangle_matrix_ids <- function(file_path, ids) {
  n <- length(ids)
  expected <- n*(n+1)/2
  vals <- tryCatch(scan(file_path, what=numeric(), quiet=TRUE),
                   error=function(e) numeric(0))
  
  if (length(vals) == expected) {
    mat <- matrix(0, n, n); idx <- 1L
    for (i in seq_len(n)) {
      mat[i, 1:i] <- vals[idx:(idx+i-1L)]
      idx <- idx + i
    }
  } else {
    raw_lines <- readLines(file_path, warn = FALSE)
    keep <- nzchar(trimws(raw_lines)) & !grepl("^\\s*(#|//)", raw_lines)
    lines <- raw_lines[keep]
    if (length(lines) < n) stop(sprintf("K file has %d useful lines; need %d.", length(lines), n))
    mat <- matrix(0, n, n)
    for (i in seq_len(n)) {
      nums <- scan(text = lines[i], what = numeric(), quiet = TRUE)
      if (length(nums) == 0) stop(sprintf("Line %d has no numbers.", i))
      if (length(nums) > i) nums <- nums[1:i]
      mat[i, 1:length(nums)] <- nums
    }
  }
  
  rownames(mat) <- colnames(mat) <- ids
  mat <- (mat + t(mat)) - diag(diag(mat))
  mat
}

compute_maf <- function(X) {
  nAA <- colSums(X ==  1L, na.rm = TRUE)
  nAB <- colSums(X ==  0L, na.rm = TRUE)
  nBB <- colSums(X == -1L, na.rm = TRUE)
  n_called <- nAA + nAB + nBB
  p1 <- (2*nAA + nAB) / (2*pmax(n_called, 1L))
  maf <- pmin(p1, 1 - p1)
  maf[n_called == 0] <- NA_real_
  maf
}

sanitize_X <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- 0
  if (ncol(X) == 0) return(X)
  
  zv <- apply(X, 2, function(v) {
    v2 <- v[is.finite(v)]
    length(v2) == 0 || sd(v2) == 0
  })
  
  if (all(zv)) {
    stop("sanitize_X(): all SNP columns have zero variance or no finite values. ",
         "Conversion likely produced all NA/constant columns.")
  }
  
  if (any(zv)) X <- X[, !zv, drop = FALSE]
  
  X <- scale(X, center = TRUE, scale = FALSE)
  X[!is.finite(X)] <- 0
  X
}

## ========= LOAD GENOTYPE =========
cat("Reading genotype table...\n")
geno <- data.table::fread(genotype_file, header = TRUE)

meta_cols <- match("QCcode", names(geno))
if (is.na(meta_cols)) stop("Could not find 'QCcode' in HapMap header. Check HapMap column names.")

stopifnot(
  ncol(geno) > meta_cols,
  snp_col %in% names(geno),
  chrom_col %in% names(geno)
)

sample_ids <- colnames(geno)[(meta_cols+1):ncol(geno)]

individuals_data <- as.matrix(geno[, lapply(.SD, as.character), .SDcols = sample_ids])
X_all_raw <- t(individuals_data)
rownames(X_all_raw) <- norm_ids(sample_ids)

cat("Raw genotype token examples (unique from a small block):\n")
u <- unique(as.vector(X_all_raw[1:80, 1:30]))
u <- u[!is.na(u)]
u <- u[order(nchar(u), u)]
print(head(u, 200))

snp_ids     <- make.names(geno[[snp_col]], unique = TRUE)
snp_chr_map <- setNames(geno[[chrom_col]], snp_ids)

cat("Converting genotypes using per-SNP allele inference...\n")
X_all <- convert_hapmap_calls_to_101(X_all_raw)
rownames(X_all) <- rownames(X_all_raw)
colnames(X_all) <- snp_ids

report_X("After conversion", X_all)
called_per_snp <- colSums(!is.na(X_all))
cat("Called-per-SNP summary:\n")
print(summary(called_per_snp))

## ========= LOAD PHENOTYPE =========
read_pheno <- function(path, fam_col = 6L) {
  if (grepl("\\.fam$", path, ignore.case = TRUE)) {
    fam <- fread(path, header = FALSE)
    data.table(sample_id = fam[[1]], y = as.numeric(fam[[fam_col]]))
  } else {
    ph <- fread(path, sep = "\t", header = TRUE)
    data.table(sample_id = ph[[1]], y = as.numeric(ph[[2]]))
  }
}

phen_dt <- read_pheno(phenotype_file, fam_col = 6L)
phen_dt$sample_id <- norm_ids(phen_dt$sample_id)

common_ids <- sort(intersect(phen_dt$sample_id, rownames(X_all)))
if (length(common_ids) == 0) stop("No overlap between phenotype and genotype sample IDs")

X_all <- X_all[common_ids, , drop = FALSE]
y     <- phen_dt[match(common_ids, phen_dt$sample_id), y]
names(y) <- rownames(X_all)

report_X("After align", X_all)

## ========= LOAD K =========
cat("Reading kinship (K)...\n")
K <- read_lower_triangle_matrix_ids(relationship_matrix_file, common_ids)
K <- K[common_ids, common_ids, drop = FALSE]
K <- (K + t(K))/2

# ======= FIX: ensure K is PSD using nearPD (no custom function needed) =======
cat("Fixing K using nearPD...\n")
K <- as.matrix(Matrix::nearPD(K, corr = FALSE)$mat)
diag(K) <- diag(K) + 1e-6
K <- (K + t(K))/2
storage.mode(K) <- "double"

cat("K eigenvalue summary after nearPD:\n")
eK <- eigen(K, symmetric=TRUE, only.values=TRUE)$values
print(summary(eK))
cat("min eigen:", min(eK), "\n")

## ========= LD FILTER =========
if (isTRUE(use_ld_filter)) {
  cat("Applying LD filter using file:", ld_file, "\n")
  
  ld <- read.csv(ld_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  needed_cols <- c("Locus1", "Position1", "Locus2", "Position2", "R.2")
  if (!all(needed_cols %in% names(ld))) {
    stop("LD file missing columns: ", paste(setdiff(needed_cols, names(ld)), collapse=", "))
  }
  
  ld_sub <- ld[ld[["R.2"]] >= ld_r2_threshold, , drop = FALSE]
  if (nrow(ld_sub) == 0) {
    warning("LD filter: no SNP pairs with R² >= ", ld_r2_threshold, ". Skipping LD filter.")
  } else {
    make_snp_id <- function(chr, pos) paste0("S", chr, "_", pos)
    
    snps_ld_raw <- unique(c(
      make_snp_id(ld_sub$Locus1, ld_sub$Position1),
      make_snp_id(ld_sub$Locus2, ld_sub$Position2)
    ))
    
    qtn_id  <- make.names(qtn_id_raw, unique = TRUE)
    snps_ld <- make.names(union(snps_ld_raw, qtn_id), unique = TRUE)
    
    keep_cols <- colnames(X_all) %in% snps_ld
    cat("LD filter kept ", sum(keep_cols), " SNPs out of ", ncol(X_all), "\n")
    
    if (sum(keep_cols) < 10) {
      warning("LD filter kept <10 SNPs; skipping LD filter (keeping all SNPs).")
    } else {
      X_all <- X_all[, keep_cols, drop = FALSE]
    }
  }
  
  report_X("After LD", X_all)
}

## ========= MAF FILTER =========
cat("Computing MAF...\n")
maf_values <- compute_maf(X_all)
print(summary(maf_values))
cat("#MAF NA:", sum(is.na(maf_values)), "\n")

if (isTRUE(use_maf_filter)) {
 keep_snps <- !is.na(maf_values) & maf_values <= maf_threshold
cat("#SNPs maf<=threshold:", sum(keep_snps), "\n")
X_filtered <- X_all[, keep_snps, drop = FALSE]

if (ncol(X_filtered) == 0) {
 warning("MAF filter removed all SNPs; skipping MAF filter (keeping all SNPs).")
X_filtered <- X_all
}
} else {
 X_filtered <- X_all
}
report_X("After MAF", X_filtered)

if (is.finite(max_snps) && ncol(X_filtered) > max_snps) {
 set.seed(seed)
pick <- sample.int(ncol(X_filtered), max_snps)
X_filtered <- X_filtered[, pick, drop = FALSE]
}

## ========= SANITIZE =========
X_filtered <- sanitize_X(X_filtered)
report_X("After sanitize", X_filtered)

## ========= FINAL ALIGNMENT GUARDS =========
y <- as.numeric(y)
stopifnot(
 identical(rownames(X_filtered), rownames(K)),
identical(rownames(K), colnames(K)),
length(y) == nrow(K),
length(y) == nrow(X_filtered),
ncol(X_filtered) > 0
)

## ========= LOAD YOUR FUNCTIONS =========
# Make sure residual_perm_test() and fit_mixed_random_forest() are defined
#source(file.path(r_resources_dir, "MRF_functions.R"))
#=========FIT MRF=========
set.seed(seed)
n_estimators <- 50
max_depth    <- 10

fit_result <- fit_mixed_random_forest(
  X = X_filtered,
  y = y,
  K = K,
  n_estimators = n_estimators,
  max_depth = max_depth
)



#=========FEATURE IMPORTANCE=========
#tree_feature_indices collects split feature indices from a tree
#zero_based enables converting 0-based indices to 1-based R indices for safe vector indexing

tree_feature_indices <- function(node) {
  if (is.null(node$feature_index)) return(integer(0))
  c(node$feature_index,
    tree_feature_indices(node$left),
    tree_feature_indices(node$right))
}

#compute_feature_importance_simple computes split-frequency importance across trees
#It counts feature occurrences in internal split nodes and averages by the number of trees


compute_feature_importance_simple <- function(trees, n_features) {
  imp <- numeric(n_features)
  for (tr in trees) {
    idxs <- tree_feature_indices(tr)
    idxs <- idxs[idxs >= 1L & idxs <= n_features]
    if (length(idxs)) imp[idxs] <- imp[idxs] + 1
  }
  imp / length(trees)
}



fi <- compute_feature_importance_simple(
  trees = fit_result$trees,
  n_features = ncol(X_filtered)
)
filtered_snp_names <- colnames(X_filtered)

snp_chr <- setNames(snp_chr_map[filtered_snp_names], filtered_snp_names)

feature_importance_df <- data.frame(
  SNP        = colnames(X_filtered),
  Importance = as.numeric(fi),
  Chromosome = unname(snp_chr),
  stringsAsFactors = FALSE
)

feature_importance_df <- feature_importance_df[order(-feature_importance_df$Importance), ]

out_csv <- sprintf("feature_importance_%s.csv",
                   format(Sys.time(), "%Y%m%d_%H%M%S"))

fwrite(feature_importance_df, file = out_csv, quote = FALSE)
cat("Saved:", out_csv, "\n")
print(head(feature_importance_df, 10))

## ========= RUN RESIDUAL PERM TEST =========
if (isTRUE(run_residual_perm)) {
  res <- residual_perm_test(
    y = y,
    X = X_filtered,
    K = K,
    B = perm_B,
    test_frac = perm_test_frac,
    rf_trees = perm_rf_trees,
    mtry = NULL,
    min_node_size = 1,
    seed = perm_seed,
    loco_mask = NULL,
    out_prefix = out_prefix,
    save_plots = save_plots
  )
}

save(X_filtered, y, K, filtered_snp_names, snp_chr_map, file = "mrf_inputs.RData")

###################################### EXTRA #######################
#saving all the info
names(res)
str(res, max.level = 2)


library(data.table)

ts <- format(Sys.time(), "%Y%m%d_%H%M%S")

# 1) One-line run summary
run_summary <- data.frame(
  timestamp = ts,
  out_prefix = res$out_prefix,
  B = length(res$T_perm),
  T_obs = res$T_obs,
  p_emp = res$p_emp,
  mse_null = res$mse_null,
  mse_full = res$mse_full,
  delta_mse = res$mse_null - res$mse_full,  # same as T_obs (conceptually)
  n_train = length(res$train_id),
  n_test  = length(res$test_id),
  stringsAsFactors = FALSE
)

fwrite(run_summary, file = sprintf("%s_summary_%s.csv", res$out_prefix, ts))
cat("Saved summary CSV\n")

# 2) Save permutation null distribution
perm_df <- data.frame(
  b = seq_along(res$T_perm),
  T_perm = as.numeric(res$T_perm)
)
fwrite(perm_df, file = sprintf("%s_Tperm_%s.csv", res$out_prefix, ts))
cat("Saved permutation distribution CSV\n")

# 3) Save the train/test split indices (for reproducibility)
split_df <- data.frame(
  train_id = res$train_id
)
fwrite(split_df, file = sprintf("%s_train_id_%s.csv", res$out_prefix, ts))

split_df2 <- data.frame(
  test_id = res$test_id
)
fwrite(split_df2, file = sprintf("%s_test_id_%s.csv", res$out_prefix, ts))
cat("Saved split IDs CSVs\n")

# 4) Save the whole object as RDS (best practice)
saveRDS(res, file = sprintf("%s_res_%s.rds", res$out_prefix, ts))
cat("Saved res object as RDS\n")


##########
mrf_summary <- data.frame(
  timestamp = ts,
  n = nrow(X_filtered),
  p = ncol(X_filtered),
  n_estimators = n_estimators,
  max_depth = max_depth,
  seed = seed,
  stringsAsFactors = FALSE
)
fwrite(mrf_summary, file = sprintf("mrf_summary_%s.csv", ts))





####################### plots ##########################
tperm <- res$T_perm
tobs  <- res$T_obs

png(sprintf("%s_Tperm_ecdf.png", res$out_prefix), width = 1200, height = 900, res = 150)

plot(ecdf(tperm),
     main = "ECDF of permutation null distribution",
     xlab = expression(T),
     ylab = "ECDF")

abline(v = tobs, lwd = 3, lty = 2)

# sombra da região T >= T_obs (para o seu teste: maior é melhor)
# (para o seu caso, como T_obs é negativo, isso ainda é válido)
x_right <- seq(tobs, max(tperm), length.out = 200)
y_right <- ecdf(tperm)(x_right)
polygon(c(x_right, rev(x_right)),
        c(y_right, rep(0, length(y_right))),
        density = NA)

legend("bottomright",
       legend = c(
         sprintf("T_obs = %.6f", tobs),
         sprintf("p_emp = %.4f", res$p_emp)
       ),
       bty = "n")

dev.off()
################

library(ggplot2)

tperm <- res$T_perm
tobs  <- res$T_obs

# constrói a densidade UMA vez
d <- density(tperm, adjust = 1.1)
dens_df <- data.frame(x = d$x, y = d$y)

# pega só a parte da cauda para sombrear (x >= T_obs)
tail_df <- subset(dens_df, x >= tobs)

p <- ggplot(dens_df, aes(x = x, y = y)) +
  # curva principal (null)
  geom_area(fill = "#CFE8F3", alpha = 0.9) +
  geom_line(color = "#6BAED6", linewidth = 1.2) +
  
  # sombreado da cauda (p-value region) sob a MESMA curva
  geom_area(data = tail_df, aes(x = x, y = y),
            fill = "#F6C1CC", alpha = 0.75) +
  
  # linha do observado
  geom_vline(xintercept = tobs, linetype = "dashed",
             linewidth = 1.2, color = "#D97A7A") +
  
  # rótulos
  annotate("text",
           x = tobs,
           y = max(dens_df$y) * 0.95,
           label = "T_obs",
           angle = 90,
           vjust = -0.4,
           color = "#8C3B3B",
           size = 4) +
  
  annotate("text",
           x = max(dens_df$x),
           y = max(dens_df$y) * 0.90,
           label = "Tail area = p_emp",
           hjust = 1,
           color = "#8C3B3B",
           size = 4) +
  
  labs(
    title = "Permutation-based null distribution",
    subtitle = sprintf(
      "Good simulation scenario | r² ≥ 0.7\nT_obs = %.6f | p_emp = %.4f | B = %d",
      res$T_obs, res$p_emp, length(tperm)
    ),
    x = expression(T == MSE[null] - MSE[full]),
    y = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 12, lineheight = 1.15),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.margin = margin(t = 20, r = 20, b = 15, l = 15)
  ) +
  coord_cartesian(clip = "off")

ggsave(
  sprintf("%s_Tperm_density_tailshade_r2_0.7_good_ames.png", res$out_prefix),
  p, width = 8, height = 6, dpi = 300
)





###############################

library(ggplot2)

# Extract values
tperm <- as.numeric(res$T_perm)
tobs  <- as.numeric(res$T_obs)
pemp  <- res$p_emp

# -----------------------------
# Build histogram manually
# -----------------------------
h <- hist(tperm, breaks = 20, plot = FALSE)

hist_df <- data.frame(
  xmin  = head(h$breaks, -1),
  xmax  = tail(h$breaks, -1),
  count = h$counts
)

# Midpoint + tail flag
hist_df$xmid <- (hist_df$xmin + hist_df$xmax) / 2
hist_df$tail <- hist_df$xmid >= tobs

# -----------------------------
# Plot
# -----------------------------
library(ggplot2)

tperm <- as.numeric(res$T_perm)
tobs  <- as.numeric(res$T_obs)
pemp  <- res$p_emp

# Histogram bins
h <- hist(tperm, breaks = "FD", plot = FALSE)

hist_df <- data.frame(
  xmin  = head(h$breaks, -1),
  xmax  = tail(h$breaks, -1),
  count = h$counts
)

hist_df$xmid <- (hist_df$xmin + hist_df$xmax) / 2
hist_df$tail <- hist_df$xmid >= tobs

# Plot
x_max <- max(hist_df$xmax)
x_min <- min(hist_df$xmin)
x_range <- x_max - x_min

p_perm <- ggplot(hist_df) +
  
  geom_rect(
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = 0,
      ymax = count,
      fill = tail
    ),
    color = "black",
    linewidth = 0.3
  ) +
  
  # 🎨 Color palette (muted, publication style)
  scale_fill_manual(
    values = c(
      "TRUE" = "#E6E6E6",
      "FALSE"  = "#6A1B9A"
    ),
    guide = "none"
  ) +
  
  geom_vline(
    xintercept = tobs,
    linetype = "dashed",
    linewidth = 0.7,
    color = "black"
  ) +
  
  # Label T_obs
  annotate(
    "text",
    x = tobs,
    y = max(hist_df$count) * 0.9,
    label = "T[obs]",
    parse = TRUE,
    angle = 90,
    vjust = -0.4,
    size = 4
  ) +
  
  # 📦 p-value box (top-right)
  annotate(
    "label",
    x = x_max + 0.08 * x_range,   # 🔥 desloca pra direita
    y = max(hist_df$count) * 0.8,
    label = paste0("p_emp = ", sprintf("%.4f", pemp)),
    hjust = 0,
    size = 4,
    label.size = 0.3,
    fill = "white",
    color = "black"
  ) +
  labs(
    x = "T = MSE_null - MSE_full",
    y = "Count"
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text  = element_text(color = "black"),
    axis.line  = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave(
  filename = sprintf("%s_Tperm_histogram_color.png", res$out_prefix),
  plot = p_perm,
  width = 6.5,
  height = 4.5,
  dpi = 600
)


node$feature_indices
