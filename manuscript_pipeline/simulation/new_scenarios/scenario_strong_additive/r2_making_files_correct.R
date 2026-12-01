ld <- read.table("LD_S8_112769451_allPairs.txt",
                 header = TRUE, sep = "\t", check.names = TRUE)

# coluna de r2
r2_col <- "R.2"

# thresholds desejados
thresholds <- c(0.9, 0.7, 0.5, 0.3, 0.1)

# colunas que queremos manter no output
cols_to_keep <- c("Locus1", "Position1", "Site1",
                  "Locus2", "Position2", "Site2",
                  "Dist_bp", "R.2", "DPrime", "pDiseq", "N")

for (thr in thresholds) {
  
  sub <- ld[ld[[r2_col]] >= thr, cols_to_keep, drop = FALSE]
  
  ## REMOVE LINHAS COM QUALQUER NA
  sub <- sub[complete.cases(sub), ]
  
  out <- sprintf("LD_QTN_S8_112769451_r2_ge_%.1f.csv", thr)
  write.csv(sub, out, row.names = FALSE)
  
  cat("r² >=", thr, ": ", nrow(sub),
      " SNPs salvos (sem NA) em", out, "\n")
}

###combine files


files <- sprintf("LD_QTN_S8_112769451_r2_ge_%.1f.csv",
                 c(0.9, 0.7, 0.5, 0.3, 0.1))

all_ld <- do.call(rbind, lapply(files, function(f) {
  df <- read.csv(f)
  df[complete.cases(df), ]
}))

write.csv(all_ld,
          "LD_QTN_all_S8_112769451_thresholds_combined.csv",
          row.names = FALSE)



###### combinar os files



thresholds <- c(0.9, 0.7, 0.5, 0.3, 0.1)

files <- list.files(pattern = "^LD_QTN_.*_r2_ge_.*\\.csv$")

# Extrai QTNs automaticamente (S<chr>_<pos>)
qtns <- unique(sub("^LD_QTN_(S[0-9]+_[0-9]+)_r2_ge_.*$", "\\1", files))

cat("QTNs encontrados:\n")
print(qtns)

read_ld_safe <- function(file, thr) {
  if (!file.exists(file)) return(NULL)
  
  df <- tryCatch(
    read.csv(file, stringsAsFactors = FALSE, check.names = TRUE),
    error = function(e) return(NULL)
  )
  
  # Se não leu nada ou está vazio, ignora
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  # Só adiciona colunas se tiver linhas
  df$QTN <- sub("^LD_QTN_(S[0-9]+_[0-9]+)_r2_ge_.*$", "\\1", basename(file))
  df$r2_thr <- thr
  df
}

for (thr in thresholds) {
  
  pattern_thr <- sprintf("_r2_ge_%.1f\\.csv$", thr)
  files_thr <- files[grepl(pattern_thr, files)]
  
  # Lê todos (alguns podem virar NULL)
  dfs <- lapply(files_thr, read_ld_safe, thr = thr)
  dfs <- Filter(Negate(is.null), dfs)
  
  if (length(dfs) == 0) {
    cat("SKIP | r² >=", thr, ": nenhum arquivo com linhas.\n")
    next
  }
  
  combined <- do.call(rbind, dfs)
  
  # (opcional) remove duplicatas exatas
  combined <- unique(combined)
  
  out <- sprintf("LD_QTN_ALL_r2_ge_%.1f_combined.csv", thr)
  write.csv(combined, out, row.names = FALSE)
  
  cat("OK | r² >=", thr,
      "| QTNs com dados:", length(unique(combined$QTN)),
      "| linhas:", nrow(combined),
      "| arquivo:", out, "\n")
}


