caminho_completo <- "/Users/talissa2/Documents/analysis_phd/simulations/simple_phenotypes_sorghum/markers_sorghum_panel.txt"
data <- read.delim(caminho_completo)
str(data)

library(simplePHENOTYPES) 
#Each column of the matrix “heritability” will be assigned to a different trait. In this case, simplePHENOTYPES will loop over each row of h2, keeping all other variables constant.

##########PERFECT SCENARIO #########################
create_phenotypes(geno_obj = data,
                  add_effect = 0.8, 
                  add_QTN_num = 2,
                  seed = 200,
                  big_add_QTN_effect = 1.0,
                  h2 = 0.99,
                  rep = 5,
                  model = "A",
                  to_r = TRUE,
                  remove_QTN = FALSE,
                  constraints = list(maf_above = 0.01,
                                     maf_below = 0.06),
                  output_format = "multi-file",
                  out_geno = "BED",
                  quiet = F,
                  home_dir = "~/Documents/analysis_phd/permuta_data/simulation1")

################## bad scenario ###############################
create_phenotypes(geno_obj = data,
  add_effect = 0.1,
  add_QTN_num = 2,
  big_add_QTN_effect = 0.1,
  h2 = 0.1,
  rep = 5,
  model = "A",
  output_format = "multi-file",
  to_r = TRUE,
  constraints = list(maf_above = 0.01,
                     maf_below = 0.06),
  out_geno = "BED",
  quiet = F,
  home_dir = "~/Documents/analysis_phd/permuta_data/simulation2")


############################# null scenario ##############################
create_phenotypes(geno_obj = data,
                  add_effect = 0.1,
                  add_QTN_num = 0,
                  big_add_QTN_effect = 0.5,
                  h2 = 0.5,
                  ntraits = 1,
                  rep = 100,
                  model = "A",
                  output_format = "gemma",
                  to_r = TRUE,
                  constraints = list(maf_above = 0.01,
                                     maf_below = 0.06),
                  out_geno = "BED",
                  quiet = F,
                  home_dir = "~/Documents/analysis_phd/MRF_R/scenario_permutation/null_herit")




write.csv(pheno, file = "/Users/talissa2/Documents/analysis_phd/MM_RF_model_test/pheno.csv", row.names = FALSE)



#####filter badex on low MAF + select this QTNs as possible QTNs list
#### add another list where we select QTNs that are only in LD with the causal rare QTN
create_phenotypes(geno_obj = data,
                  add_effect = 0.8, 
                  add_QTN_num = 2,
                  big_add_QTN_effect = 1.0,
                  h2 = 0.99,
                  rep = 5,
                  model = "A",
                  architecture = "partially",
                  to_r = TRUE,
                  constraints = list(maf_above = 0.01,
                                     maf_below = 0.06),
                  output_format = "multi-file",
                  out_geno = "BED",
                  quiet = F,
                  home_dir = "~/Documents/analysis_phd/permuta_data/scenario1")


create_phenotypes(
  geno_obj = data,
  add_QTN_num = 3,
  h2 = c(0.8, 0.7),
  add_effect = c(0.4, 0.6),
  rep = 5,
  seed = 200,
  architecture = "LD",
  out_geno = "BED",
  output_format = "multi-file",
  to_r = TRUE,
  constraints = list(maf_above = 0.01,
                     maf_below = 0.06),
  ld_max =0.9,
  ld_min =0.3,
  model = "A",
  ld_method = "composite",
  type_of_ld = "indirect",
  home_dir = "~/Documents/analysis_phd/permuta_data/scenario_LD/good_scenario")
