#### maize file
library(data.table)

geno <- fread("/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  showProgress = TRUE,
  nThread = 8
)

str(geno)

#sorghum file
#caminho_completo <- "/Users/talissa2/Documents/analysis_phd/simulations/simple_phenotypes_sorghum/markers_sorghum_panel.txt"
#data <- read.delim(caminho_completo)
#str(data)

library(simplePHENOTYPES) 
#Each column of the matrix “heritability” will be assigned to a different trait. In this case, simplePHENOTYPES will loop over each row of h2, keeping all other variables constant.


#dominance 
create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  dom_effect = 0.8,
  dom_QTN_num = 2,
  seed = 12346,
  h2 = 0.99,
  rep = 100,
  model = "D",
  constraints = list(
    maf_above = 0.04,
    maf_below = 0.06
  ),
  output_format = "multi-file",
  out_geno = "BED",
  quiet = FALSE,
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/good_scenario_dominance_AMES_panel"
)

#scenario combined medium heritability
create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  
  architecture = "partially",
  ntraits = 4,
  
  # IMPORTANT: additive + dominance + epistasis together
  model = "ADE",
  
  # Pleiotropic QTNs shared across traits
  pleio_a = 2,
  pleio_d = 2,
  pleio_e = 2,
  
  # Trait-specific QTNs for each of the 4 traits
  trait_spec_a_QTN_num = c(4, 4, 4, 4),
  trait_spec_d_QTN_num = c(2, 1, 1, 1),
  trait_spec_e_QTN_num = c(4, 4, 4, 4),
  
  # Effects
  add_effect = c(0.5, 0.5, 0.5, 0.5),
  dom_effect = c(0.2, 0.2, 0.2, 0.2),
  epi_effect = c(0.3, 0.3, 0.3, 0.3),
  
  # Epistasis: pairwise additive x additive interaction
  epi_interaction = 2,
  
  # Heritability for each trait
  h2 = c(0.5, 0.3, 0.6, 0.6),
  
  rep = 100,
  seed = 1388,
  
  constraints = list(
    maf_above = 0.0003,
    maf_below = 0.04
  ),
  
  output_format = "multi-file",
  out_geno = "BED",
  
  quiet = FALSE,
  
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/scenario_combined"
)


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
######## null

create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  add_effect = 0.1,
  add_QTN_num = 0,
  seed = 12348,
  h2 = 0.5,
  rep = 100,
  model = "A",
  constraints = list(
    maf_above = 0.04,
    maf_below = 0.06
  ),
  output_format = "gemma",
  out_geno = "BED",
  quiet = FALSE,
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/null_scenario_AMES_panel/gemma"
)


write.csv(pheno, file = "/Users/talissa2/Documents/analysis_phd/MM_RF_model_test/pheno.csv", row.names = FALSE)




## epistasis scenario 
create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  
  # One trait only
  ntraits = 1,
  model = "E",
  
  # A x A epistasis: pairwise interaction between two markers
  epi_interaction = 2,
  
  # Number of epistatic interactions
  epi_QTN_num = 4,
  
  # Moderate epistatic effect
  epi_effect = 0.5,
  
  # Heritability
  h2 = 0.6,
  
  rep = 100,
  seed = 1388,
  
  constraints = list(
    maf_above = 0.0003,
    maf_below = 0.04
  ),
  
  output_format = "gemma",
  out_geno = "BED",
  quiet = FALSE,
  
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/scenario_epistasis/gemma_docs"
)




#####dominance 
create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  
  # One-trait weak dominance scenario
  ntraits = 1,
  model = "D",
  
  # Number of dominance QTNs
  dom_QTN_num = 4,
  
  # Weak dominance effect
  dom_effect = 0.8,
  
  # Lower/moderate heritability for a weak scenario
  h2 = 0.99,
  
  rep = 100,
  seed = 1009,
  
  constraints = list(
    maf_above = 0.0003,
    maf_below = 0.04
  ),
  
  output_format = "gemma",
  out_geno = "BED",
  
  quiet = FALSE,
  
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/scenario_strong_dominance"
)



###### 
create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  
  # One-trait weak dominance scenario
  ntraits = 1,
  model = "A",
  
  # Number of dominance QTNs
  add_QTN_num  = 2,
  
  # Weak dominance effect
  add_effect = 0.1,
  
  # Lower/moderate heritability for a weak scenario
  h2 = 0.10,
  
  rep = 100,
  seed = 10004,
  
  constraints = list(
    maf_above = 0.0001,
    maf_below = 0.005
  ),
  
  output_format = "gemma",
  out_geno = "BED",
  
  quiet = FALSE,
  
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/new_scenarios/scenario_weak_additive/gemma_docs"
)




create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  
  # One-trait weak additive scenario
  ntraits = 1,
  model = "D",
  
  # Number of additive QTNs
  dom_QTN_num = 4,
  
  # Weak additive effects
  dom_effect = c(0.8, 0.6),
  
  # Lower/moderate heritability
  h2 = 0.9,
  
  rep = 100,
  seed = 1277,
  
  constraints = list(
    maf_above = 0.00003,
    maf_below = 0.008
  ),
  
  output_format = "gemma",
  out_geno = "BED",
  
  quiet = FALSE,
  
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/new_scenarios/scenario_strong_dominance_4/gemma_docs"
)




create_phenotypes(
  geno_file = "/Users/talissa2/Documents/analysis_phd/permuta_data/Ames_Data/Ames_panel.hmp.txt",
  
  # Two-trait partially pleiotropic ADE architecture
  ntraits = 2,
  architecture = "partially",
  model = "ADE",
  
  # Additive QTNs:
  # 1 pleiotropic additive QTN shared by both traits
  # plus 1 trait-specific additive QTN per trait
  pleio_a = 1,
  trait_spec_a_QTN_num = c(1, 1),
  
  # Dominance QTNs:
  # 1 pleiotropic dominance QTN shared by both traits
  # plus 1 trait-specific dominance QTN per trait
  pleio_d = 1,
  trait_spec_d_QTN_num = c(1, 1),
  
  # Epistatic QTNs:
  # 1 pleiotropic epistatic QTN shared by both traits
  # plus 1 trait-specific epistatic QTN per trait
  pleio_e = 1,
  trait_spec_e_QTN_num = c(1, 1),
  epi_interaction = 2,
  
  # Custom effect sizes.
  # For each trait:
  # effect 1 = pleiotropic QTN
  # effect 2 = trait-specific QTN
  sim_method = "custom",
  
  add_effect = list(
    Trait_1 = c(0.20, 0.10),
    Trait_2 = c(0.20, 0.10)
  ),
  
  dom_effect = list(
    Trait_1 = c(0.20, 0.10),
    Trait_2 = c(0.20, 0.10)
  ),
  
  epi_effect = list(
    Trait_1 = c(0.15, 0.075),
    Trait_2 = c(0.15, 0.075)
  ),
  
  # Heritability for each trait
  h2 = c(0.3, 0.3),
  
  # Independent residuals, same as your previous successful run
  cor_res = diag(2),
  
  rep = 100,
  seed = 1388,
  vary_QTN = FALSE,
  
  # Start with rare but feasible QTNs
  constraints = list(
    maf_above = 0.001,
    maf_below = 0.01,
    hets = NULL
  ),
  
  output_format = "gemma",
  out_geno = "BED",
  quiet = FALSE,
  
  home_dir = "~/Documents/analysis_phd/permuta_data/MRF_scripts_complete/simulation/new_scenarios/scenario_combined_new/gemma_docs"
)
