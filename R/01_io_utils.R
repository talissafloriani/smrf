# --- 01_io_utils.R ---



#Purpose:
#I/O + small helper utilities used across the pipeline.
#   This file focuses on:
#   (1) cleaning/normalizing sample/individual IDs,
#   (2) converting nucleotide/IUPAC genotype calls into {-1, 0, +1} allele coding,
#   (3) reading a relationship/kinship matrix stored as a lower-triangular file.

library(data.table)

#Normalize/standardize individual IDs so they are consistent across files
#Common issues addressed:
#- stray quotes or newline characters
#- leading/trailing whitespace
#- ":" characters (often problematic in downstream tools) converted to "."
norm_ids <- function(x) {
  x <- as.character(x)
  x <- gsub('[\r\n"]', "", x)   #remove newlines and quotes
  x <- trimws(x)               #trim leading/trailing whitespace
  gsub(":", ".", x)            #replace ":" with "." for safer identifiers
}

#convert genotype calls stored as nucleotides/IUPAC codes into integer allele coding
#inputs:
#X_all_raw: matrix/data.frame of raw genotype calls (characters), dimension N x M
#snp_alleles_vec: length-M character vector with allele pairs per SNP, e.g. "A/G" or "C/T"
#
#Output:
# X: integer matrix (N x M) coded as:
#   +1 = homozygous for allele 1 (a1)
#   -1 = homozygous for allele 2 (a2)
#   0 = heterozygous (IUPAC ambiguity code matching {a1,a2})
#   NA = missing/uncalled genotype (e.g., "", "N", NA)
convert_nucleotides_to_alleles <- function(X_all_raw, snp_alleles_vec) {
  #IUPAC heterozygous ambiguity codes and the allele pairs they represent
  # (only for the common biallelic SNP cases)
  iupac_het <- list(
    R = c("A","G"),  # A/G
    Y = c("C","T"),  # C/T
    S = c("G","C"),  # G/C
    W = c("A","T"),  # A/T
    K = c("G","T"),  # G/T
    M = c("A","C")   # A/C
  )
  
  n_samples <- nrow(X_all_raw)
  n_snps <- ncol(X_all_raw)
  
  #safety check: we must have one allele-pair string per SNP column
  stopifnot(length(snp_alleles_vec) == n_snps)
  
  #initialize output genotype matrix with integer NAs
  X <- matrix(NA_integer_, n_samples, n_snps)
  
  #loop SNP-by-SNP to parse allele definitions and recode raw calls
  for (j in seq_len(n_snps)) {
    # Parse allele pair for this SNP; accept "/" or "|" separators
    alle <- strsplit(snp_alleles_vec[j], "[/|]")[[1]]
    if (length(alle) != 2) next  # skip if not biallelic / malformed
    
    a1 <- toupper(trimws(alle[1]))  #allele 1
    a2 <- toupper(trimws(alle[2]))  #allele 2
    
    #extract raw genotype calls for this SNP and standardize to uppercase
    colj <- toupper(X_all_raw[, j])
    
    #treat empty strings, "N", and NA as missing
    colj[colj %in% c("", "N", NA)] <- NA
    
    #allocate the coded vector for this SNP
    xj <- rep(NA_integer_, length(colj))
    
    #homozygous calls: assign +1 for allele1 and -1 for allele2
    xj[colj == a1] <-  1L
    xj[colj == a2] <- -1L
    
    #heterozygous calls: if the IUPAC code corresponds exactly to {a1,a2}, code as 0
    for (code in names(iupac_het)) {
      pair <- iupac_het[[code]]
      if (setequal(pair, c(a1, a2))) xj[colj == code] <- 0L
    }
    
    #store in output matrix
    X[, j] <- xj
  }
  
  X
}

# Read a matrix stored in a "lower triangle" format and assign row/column names
# This is commonly used for relationship/kinship matrices written by some tools
#
#Inputs:
#   file_path: path to the file containing lower-triangular entries
#   ids: vector of individual IDs (length N) to use as row/column names
#
#Output:
#   A symmetric N x N numeric matrix with rownames/colnames = ids
read_lower_triangle_matrix_ids <- function(file_path, ids) {
  n <- length(ids)
  
  #fast attempt: read all numeric values from the file at once
  #if the file contains exactly N*(N+1)/2 values, interpret as the full lower triangle
  vals <- tryCatch(scan(file_path, what = numeric(), quiet = TRUE), error = function(e) numeric(0))
  
  mat <- matrix(0, n, n)
  
  if (length(vals) == n*(n+1)/2) {
    # Case 1: "packed" lower triangle stored as a single list of values
    idx <- 1L
    for (i in seq_len(n)) {
      mat[i, 1:i] <- vals[idx:(idx + i - 1L)]
      idx <- idx + i
    }
  } else {
    # Case 2: line-based lower triangle (one row per line),
    #possibly with comments/blank lines. We filter those out first
    raw_lines <- readLines(file_path, warn = FALSE)
    
    #keep non-empty lines that are not comment lines starting with "#" or "//"
    keep <- nzchar(trimws(raw_lines)) & !grepl("^\\s*(#|//)", raw_lines)
    lines <- raw_lines[keep]
    
    #read each row i and fill mat[i, 1:i]
    for (i in seq_len(n)) {
      nums <- scan(text = lines[i], what = numeric(), quiet = TRUE)
      
      #if the line has more than i values, truncate to i (defensive parsing)
      if (length(nums) > i) nums <- nums[1:i]
      
      mat[i, 1:length(nums)] <- nums
    }
  }
  
  #add IDs and symmetrize:
  #   - initial read fills lower triangle
  #   - mirror to upper triangle and keep original diagonal
  rownames(mat) <- colnames(mat) <- ids
  (mat + t(mat)) - diag(diag(mat))
}

