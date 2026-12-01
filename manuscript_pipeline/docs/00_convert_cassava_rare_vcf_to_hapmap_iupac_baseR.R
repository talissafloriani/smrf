#!/usr/bin/env Rscript

project_root <- path.expand("~/smrf_project")

vcf_file <- file.path(
  project_root,
  "cassava_project/data/cassava_Iragaba_rare_MAF005_05.vcf.gz"
)

out_file <- file.path(
  project_root,
  "cassava_project/data/cassava_Iragaba_rare_MAF005_05_hapmap_iupac.txt"
)

cat("Reading VCF:", vcf_file, "\n")

vcf_cmd <- paste("bcftools view -H", shQuote(vcf_file))
vcf <- read.table(
  pipe(vcf_cmd),
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

samples <- system(
  paste("bcftools query -l", shQuote(vcf_file)),
  intern = TRUE
)

cat("VCF variants:", nrow(vcf), "\n")
cat("Samples:", length(samples), "\n")

iupac_code <- function(ref, alt) {
  pair <- paste(sort(c(ref, alt)), collapse = "")
  
  switch(
    pair,
    "AG" = "R",
    "CT" = "Y",
    "CG" = "S",
    "AT" = "W",
    "GT" = "K",
    "AC" = "M",
    "N"
  )
}

n <- nrow(vcf)

hap <- data.frame(
  rs = paste0("cassava_", vcf[[1]], "_", vcf[[2]]),
  alleles = paste0(vcf[[4]], "/", vcf[[5]]),
  chrom = vcf[[1]],
  pos = vcf[[2]],
  strand = "+",
  assembly = "NA",
  center = "NA",
  protLSID = "NA",
  assayLSID = "NA",
  panelLSID = "NA",
  QCcode = "NA",
  stringsAsFactors = FALSE
)

geno_mat <- matrix("N", nrow = n, ncol = length(samples))
colnames(geno_mat) <- samples

for (i in seq_len(n)) {
  ref <- as.character(vcf[i, 4])
  alt <- as.character(vcf[i, 5])
  het <- iupac_code(ref, alt)
  
  gt_fields <- as.character(unlist(vcf[i, 10:ncol(vcf)]))
  gt <- sub(":.*$", "", gt_fields)
  
  geno_mat[i, gt %in% c("0/0", "0|0")] <- ref
  geno_mat[i, gt %in% c("1/1", "1|1")] <- alt
  geno_mat[i, gt %in% c("0/1", "1/0", "0|1", "1|0")] <- het
  geno_mat[i, gt %in% c("./.", ".|.", ".")] <- "N"
  
  if (i %% 5000 == 0) {
    cat("Processed", i, "variants\n")
  }
}

hap_out <- cbind(hap, as.data.frame(geno_mat, stringsAsFactors = FALSE))

cat("Writing HapMap/IUPAC:", out_file, "\n")

write.table(
  hap_out,
  file = out_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

cat("Done.\n")
cat("Output dimensions:\n")
print(dim(hap_out))

cat("\nGenotype value counts:\n")
print(sort(table(as.vector(geno_mat)), decreasing = TRUE))
