# 19_long_genes/section_19g_control_baselines.R
# What remains when baseline measurements and response estimates use different libraries?
# Unit    One control assignment within an assay, then one weighted gene contrast
# Inputs  19e data and profiles at both resolutions, 01/10 biological labels
# Outputs 19_long_genes/tables/lab{100,25}_{rotation_*,joint_*}
# From research/R in mariner_env run   Rscript 19_long_genes/section_19g_control_baselines.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/control_rotation.R")
out <- "19_long_genes/tables"
seed <- 1073L
repeats <- 24L

# 19g.1  Show one paired number in the adult RNA and contact matrices
# A selected control helps estimate starting state. Only the remaining
# controls and their corresponding mutants estimate the change.
assays <- readRDS(file.path(out,"lab100_profiles.rds"))
for (key in c("adult_exons","adult_enh","adult_hmc")) {
  a <- assays[[key]]
  print(data.frame(library = a$labels,mutant = a$mutant,group = rotation_numbers(a)))
}

# 19g.2  Ask a separate question using response variables in the balance
# Responses can be downstream of one another. Forcing their panel means
# to agree describes which other differences travel with the balanced
# response. It does not estimate causal mediation.
extra <- list(external = character(),lab_ub_ac_initial = c("adult_ub_base","adult_ac_base"),
   early = c("early_ub_base","early_ac_base","early_exons_base","early_PC1_base","early_mc_base","early_hmc_base"),
   early_RNA = "early_exons_diff",early_CG = c("early_total_diff","early_share_diff"),
   early_PC1 = "early_PC1_diff",adult_ub = "adult_ub_diff",adult_ac = "adult_ac_diff",
   adult_PC1 = "adult_PC1_diff",adult_RNA = "adult_exons_diff",
   adult_ub_ac = c("adult_ub_diff","adult_ac_diff"),adult_ub_PC1 = c("adult_ub_diff","adult_PC1_diff"),
   adult_ub_ac_RNA = c("adult_ub_diff","adult_ac_diff","adult_exons_diff"),
   adult_ub_ac_PC1_RNA = c("adult_ub_diff","adult_ac_diff","adult_PC1_diff","adult_exons_diff"))
for (tag in c("lab100","lab25")) {
  data <- readRDS(file.path(out,paste0(tag,"_genes_unrounded.rds")))
  assays <- readRDS(file.path(out,paste0(tag,"_profiles.rds")))
  save <- function(d,name) {
    suffix <- if (nrow(d) > 100L) ".tsv.gz" else ".tsv"
    write_long(d,file.path(out,paste0(tag,"_",name,suffix)),digits = 10L)
  }
  rotations <- rotate_controls(data,assays,repeats,seed)
  for (name in names(rotations)) save(rotations[[name]],name)
  print(filter(rotations$rotation_summary,measure %in% c("enh","gene","enh_gene","exons","hmc")))

  # Keep all measured genes for the conditional comparison. It does not
  # use the preceding rotations. The actual covariate names are saved.
  left <- data$main & data$panel == "Brd"
  right <- data$main & data$panel == "Etv"
  weights <- data[c("gid","panel")]
  results <- list()
  for (name in names(extra)) {
    design <- data[c(external_terms,extra[[name]])]
    weight <- entropy_weights(design,left,right)
    weights[[name]] <- weight
    contrast <- score_design(data,assays,name,weight,allowed = adult_measures)
    results[[name]] <- mutate(contrast$contrasts,balanced = paste(extra[[name]],collapse = ","))
    cat(tag,name,sum(weight > 0),sum(weight < 0),"genes\n")
  }
  save(bind_rows(results),"joint_measurements")
  save(weights,"joint_weights")
}
