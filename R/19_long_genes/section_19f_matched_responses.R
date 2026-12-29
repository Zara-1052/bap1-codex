# 19_long_genes/section_19f_matched_responses.R
# Do Brd4- and Etv1-sensitive genes respond differently in the Bap1 mutants?
# Unit    One eligible gene per group, then one biological library score
# Inputs  19e gene tables and per-assay matrices at 100 kb and 25 kb
# Outputs 19_long_genes/tables/lab*_{weights,balance,contrasts,libraries,groups}
# From research/R in mariner_env run   Rscript 19_long_genes/section_19f_matched_responses.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/matching.R")
# Keep the two early antibody sensitivity runs separate from the
# historical profiles, with the same choice used in 19e and 19f.
variant <- Sys.getenv("RNA_19_IDENTITY","historical")
stopifnot(variant %in% c("historical","exchange","exclude"))
out <- if (variant=="historical") Sys.getenv("RNA_19_REPLAY","19_long_genes/tables") else
  file.path("19_long_genes/identity",variant)
# A separate sensitivity repeats p99 calibration before tile averaging.
rescale <- identical(Sys.getenv("RNA_19_RESCALE"),"1")
if (rescale && variant!="historical") out <- file.path("19_long_genes/identity/rescaled",variant)
cat("Comparisons for",variant,"in",out,"\n")
read_genes <- function(tag) readRDS(file.path(out,paste0(tag,"_genes_unrounded.rds")))
read_assays <- function(tag) readRDS(file.path(out,paste0(tag,"_profiles.rds")))

# 19f.1  Follow adult nuclear RNA through one balanced contrast
# The two principal lists are exclusive. Give positive weight to the Brd4
# list and negative weight to the Etv1 list. Exclude genes with missing
# adjustment variables before entropy balancing.
genes <- read_genes("lab100")
adult <- read_assays("lab100")$adult_exons
eligible <- genes$main & complete.cases(genes[external_terms])
brd4 <- eligible & genes$panel == "Brd"
etv1 <- eligible & genes$panel == "Etv"
weight <- entropy_weights(genes[external_terms],brd4,etv1)
print(weight_support(weight))
print(head(data.frame(genes[weight != 0,c("name","gid","panel")],weight = weight[weight != 0])))
brd_score <- weighted_score(adult,pmax(weight,0))
etv_score <- weighted_score(adult,-pmin(weight,0))
print(data.frame(sample = adult$labels,mutant = adult$mutant,brd_score,etv_score,difference = brd_score-etv_score))
print(estimate_score(adult,brd_score-etv_score))
print(chromosome_interval(weight,adult$change,genes$chrom))

# 19f.2  Change one requirement or adjustment at a time
# Keep equal-weight comparisons on the exact same support as each balanced
# design. The final set contrasts individual or overlapping panels with
# genes outside all panels. No genotype response determines these weights.
panel_designs <- function(d) {
  primary <- d$main
  left <- d$panel == "Brd"
  right <- d$panel == "Etv"
  contact <- with(d,map_fraction >= .5 & !cre & !changed_parent &
                    is.finite(adult_enh_diff) & is.finite(early_enh_diff))
  measured <- d$full_support & d$measured
  masks <- list(primary = primary,contact_only = contact,no_RNA = measured,
    TE_ctrl10 = measured & d$adult_first_baseline >= 10,complete_map = primary & d$map_fraction >= .99,
    no_blacklist = primary & !d$artifact,outside_enh = primary & !d$enh_touch,
    outside_both = primary & !d$enh_touch & !d$lab_touch,
    normal_gc = measured & d$adult_GC_defined_mean_gc_cpm >= 10)
  designs <- lapply(masks,function(mask) {
    ok <- mask %in% TRUE
    equal_weights(ok & left,ok & right)
  })
  for (name in names(feature_sets)) {
    x <- d[feature_sets[[name]]]
    keep <- primary & complete.cases(x)
    designs[[paste0("equal_",name)]] <- equal_weights(keep & left,keep & right)
    designs[[name]] <- entropy_weights(x,keep & left,keep & right)
  }
  compare <- list(Brd = left,Etv = right,Etv_up = d$panel == "Etv_up",both_down = d$panel == "both_down",
                  opposite = d$panel == "opposite",all_selected_Brd = d$brd4_loss,all_selected_Etv = d$etv1_loss)
  for (name in names(compare)) {
    designs[[paste0(name,"_vs_other")]] <- equal_weights(primary & compare[[name]],primary & d$panel == "other")
  }
  designs
}

# 19f.3  Check balance on measured covariates, including those not imposed
# The standard deviation in the denominator includes both arms, with unit
# weight per gene. Each arm's displayed spread uses its fitted weights.
balance_table <- function(data,label,weights) {
  fields <- c(expression_terms,normal_terms,state_terms,"d8_gene","adult_PC1_base","adult_enh_base","early_enh_base",
              "adult_ac_base","adult_exons_base","adult_ub_base","adult_mc_base","adult_hmc_base","adult_atac_base")
  bind_rows(lapply(fields,function(key) {
    eligible <- weights != 0 & is.finite(data[[key]])
    w <- rescale_weights(weights[eligible])
    x <- as.numeric(data[[key]][eligible])
    mean1 <- sum(w[w > 0]*x[w > 0])
    mean0 <- -sum(w[w < 0]*x[w < 0])
    scale <- sqrt(mean((x-mean(x))^2))
    data.frame(design = label,covariate = key,mean1,mean0,
      sd1 = sqrt(sum(w[w > 0]*(x[w > 0]-mean1)^2)),sd0 = sqrt(-sum(w[w < 0]*(x[w < 0]-mean0)^2)),
      n1 = sum(w > 0),n0 = sum(w < 0),std_difference = if (scale > 0) (mean1-mean0)/scale else NA_real_)
  }))
}

# 19f.4  Within-panel changes and sign counts supplement the direct contrast
# A sign among genes is a point estimate. Only the biological libraries
# contribute to the uncertainty on the panel score.
panel_summary <- function(data,assays) {
  labels <- c("Brd","Etv","Etv_up","both_down","opposite","other","main",contact_panels)
  rows <- list()
  for (a in assays) for (label in labels) {
    member <- if (label %in% names(data)) data[[label]] else data$panel == label
    keep <- member & data$main & a$valid
    if (sum(keep) < 2L) next
    y <- a$change[keep]
    fit <- estimate_score(a,colMeans(a$x[keep, ,drop = FALSE]))
    quartile <- quantile(y,c(.25,.5,.75),names = FALSE)
    rows[[length(rows)+1L]] <- data.frame(metric = a$name,age = a$age,stage = a$stage,units = a$units,
      panel = label,n = sum(keep),positive = sum(y > 0),negative = sum(y < 0),
      q25 = quartile[1],median = quartile[2],q75 = quartile[3],fit)
  }
  bind_rows(rows)
}

# 19f.5  First compare all eligible genes at each resolution
# 19h repeats the comparison on common support. Different resolutions can
# have different eligibility even when the two contact maps share donors.
for (tag in c("lab100","lab25")) {
  data <- read_genes(tag)
  assays <- read_assays(tag)
  designs <- panel_designs(data)
  weights <- data.frame(select(data,gid,name,chrom,panel,main),designs,check.names = FALSE)
  save <- function(x,label,digits = 10L) {
    write_long(x,file.path(out,paste0(tag,"_",label,".tsv.gz")),digits)
  }
  save(weights,"weights",12L)
  balance <- bind_rows(lapply(names(designs),function(label) balance_table(data,label,designs[[label]])))
  save(balance,"balance",NULL)
  print(filter(balance,design == "external",covariate %in% external_terms) %>% select(covariate,mean1,mean0,std_difference))
  estimates <- lapply(names(designs),function(label) score_design(data,assays,label,designs[[label]]))
  contrasts <- bind_rows(lapply(estimates,"[[","contrasts"))
  libraries <- bind_rows(lapply(estimates,"[[","libraries"))
  save(contrasts,"contrasts")
  save(libraries,"libraries")
  save(panel_summary(data,assays),"groups")
  print(filter(contrasts,design == "external",age == "adult",
       metric %in% c("enh","gene","ac","exons","mc","hmc","share","ub")) %>%
       select(metric,estimate,lo,hi,chr_lo,chr_hi))
}
