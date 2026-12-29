# 29_polycomb/section_29d2_predictors.R
# What do the chromatin, DNA and RNA measurements add to a H2AK119ub-only prediction?
# Unit    one predeclared or exploratory feature set, its included summits and chromosome folds
# Inputs  29d1 measurements for every H2AK119ub gain
# Outputs 29_polycomb/tables/prediction/ predictor lists, model populations, held-out fold labels and historical omissions
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29d2_predictors.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/active_loci.R")
out <- prediction_root
outcomes <- c("me3_d","focal_d","me3_a_d","me3_b_d","me3_ld")

# 29d2.1  Build predictors by assay and by distance ----
# Exclude every adult H3K27me3 measurement. A nominal H3K27me1
# or H3K4me3 signal represents a proxy track here. Later analyses
# revisit the individual libraries and change this assumption.
fields <- function(assays,terms=c("c","d"),scales=c("","f_")) {
  unlist(lapply(scales,function(prefix)
     unlist(lapply(assays,function(k) paste0(prefix,k,"_",terms)),use.names=FALSE)),use.names=FALSE)
}
families <- list(
  H2Aub=c("Fold","Conc_ctrl","lnwidth",fields("ub",scales=c("","n_"))),
  context=c("lnref","gc","lntss","lntss_coding","protein_body","cgi","ctcf_peak",
            "wt_active_enh","wt_active_prom","e_pc_c","pc_c","e_me3_c","f_e_me3_c","n_e_me3_c","f_lnref"),
  H3K27ac=fields("ac",scales=c("","n_")),access=fields("atac",scales=c("","n_")),
  proximal=fields(c("ub","ac","atac"),scales="f_"),
  history=c(fields(c("e_ac","e_ub","e_z","e_zac","e_zub")),"e_k4_c","e_me3_d","n_e_me3_d","f_e_me3_d"),
  H2AZ=fields(c("z","zac","zub")),K36=fields(c("k36me2","k36me3")),ring=fields("ring"),
  K4=fields("k4"),K27me1=fields("k27me1"),PC1=c("pc_d","e_pc_d"),
  RNA=c("rna_cov_mean","rna_cov_change","rna_near_100_mean","rna_near_100_change",
        "rna_near_500_mean","rna_near_500_change"),
  DNA=fields(c("sum","hmc","e_sum","e_hmc")),GST=fields("gst"))
full <- unlist(families,use.names=FALSE)
core_names <- c("H2Aub","context","H3K27ac","access","proximal")
core <- unlist(families[core_names],use.names=FALSE)
reduced <- c(core,unlist(families[c("RNA","K36","PC1","ring","history","DNA")],use.names=FALSE))
stopifnot(!anyDuplicated(full))
print(families$H2Aub)
print(lengths(families))

# 29d2.2  Contrast expanding one baseline with removing one family ----
# Adding a variable to a small model and removing it from a larger
# model measure different conditional associations.
f <- families
models <- list(all=full,H2Aub=f$H2Aub,H2Aub_ac=c(f$H2Aub,f$H3K27ac),core=core,history=c(core,f$history),
   reduced=reduced,reduced_Z=c(reduced,f$H2AZ),H2AZ_control=fields(c("z","zac"),"c",""),
   H2AZ_early=fields(c("e_z","e_zac"),"c",""),Z_vs_ac="z_minus_ac",Z_vs_Zac="z_minus_zac",
   Z="z_c",ac="ac_c",remaining_ac="ac_m",K27me1_proxy="k27me1_m",P12_me3_shift="e_me3_d",
   P12_me3_ctrl="e_me3_c",begin=c(f$H2Aub,"ac_c","ac_m","atac_c","atac_d",
      "gc","lnref","lntss","protein_body","e_me3_c"),
   early_Z_ratios=c("early_z_minus_ac","early_z_minus_zac"))
for (key in names(families)) {
  if (!key %in% core_names) models[[paste0("core_add_",key)]] <- c(core,families[[key]])
  models[[paste0("all_minus_",key)]] <- setdiff(full,families[[key]])
}
additional <- list(
  ctrl_Z="z_c",ctrl_Zac="zac_c",ctrl_Zub="zub_c",ctrl_combo=c("z_c","zac_c","zub_c"),
  early_Z="e_z_c",early_Zac="e_zac_c",early_combo=c("e_z_c","e_zac_c","e_zub_c"),
  P12_me3="e_me3_d",P12_me3_region=c("e_me3_d","f_e_me3_d"),K27me1ctrl="k27me1_c",
  K27me1mut="k27me1_m",K27me1change="k27me1_d",K36me2ctrl="k36me2_c",K36me2change="k36me2_d",
  ctrl_together=c("z_c","zac_c","zub_c","k27me1_c","ring_c","k36me2_c","k36me3_c","k4_c"),
  DNA_base=c("sum_c","hmc_c"),DNA_shift=c("sum_d","hmc_d"),DNA_early=c("e_sum_c","e_hmc_c"),
  early_combo_shift=c("e_me3_d","e_z_c","e_zac_c","e_ub_c","e_ub_d","e_ac_c","e_ac_d"),
  overall_combo=c("e_me3_d","e_z_c","z_c","zac_c","ring_c","k27me1_c","k27me1_m","k36me2_c","k36me2_d","pc_d"))

# The first release also attempted removals of absent columns.
# Reproduce that decision separately and record each missing column.
initial <- models
for (key in names(additional)) {
  proposed <- additional[[key]]
  plus <- paste0("begin_add_",key)
  minus <- paste0("all_minus_",key)
  initial[[plus]] <- models[[plus]] <- c(models$begin,proposed)
  initial[[minus]] <- setdiff(full,proposed)
  if (all(proposed %in% full)) models[[minus]] <- initial[[minus]]
}
errors <- rbindlist(lapply(setdiff(names(initial),names(models)),function(label) {
  requested <- additional[[sub("^all_minus_","",label)]]
  data.table(model=label,absent=paste(setdiff(requested,full),collapse="|"),
         removed=paste(intersect(requested,full),collapse="|"),unchanged=identical(initial[[label]],full))
}))
print(errors)
fwrite(errors,file.path(out,"omitted_comparisons.tsv"),sep="\t")
tree_names <- c("H2Aub","H2Aub_ac","begin","core","history","all","reduced","reduced_Z",
    "all_minus_H2AZ","all_minus_K27me1","all_minus_history","all_minus_K36","all_minus_DNA",
    "all_minus_H3K27ac","all_minus_PC1","all_minus_ring","all_minus_RNA","all_minus_ctrl_Z",
    "all_minus_P12_me3","begin_add_ctrl_Z","begin_add_early_Z","begin_add_K27me1mut",
    "begin_add_P12_me3","begin_add_overall_combo")
stopifnot(all(tree_names %in% names(models)),!any(vapply(initial,anyDuplicated,1L)>0),
          !any(grepl("^(f_|n_)?me3",unlist(initial))))
specs <- list(ridge=models,tree=models[tree_names],first=initial)
saveRDS(specs,file.path(out,"predictors.rds"))
variable_table <- function(sets) rbindlist(lapply(sets,function(v) data.table(feature=v)),idcol="model")
for (label in names(specs))
  fwrite(variable_table(specs[[label]]),file.path(out,paste0(label,"_variables.tsv")),sep="\t")

# 29d2.3  Apply one complete-case requirement across competing models ----
# The historical screen used chromosome-specific ridge folds. The tree
# analysis uses four groups of numerically ordered training chromosomes.
# Both then fit one last model without any held-out chromosome in it.
d <- prediction_data()
required <- unique(c(unlist(models),outcomes))
absent <- setdiff(required,names(d))
if (length(absent)) stop("Missing field ",absent[1])
incomplete <- is.na(as.matrix(d[,required,with=FALSE]))
keep <- rowSums(incomplete)==0L
excluded <- which(incomplete,arr.ind=TRUE)
reasons <- data.table(landmark=d$landmark[excluded[,1]],field=required[excluded[,2]])
print(reasons[,.N,by=field])
fwrite(reasons,file.path(out,"excluded_predictors.tsv"),sep="\t")
held <- d$held
training_chr <- autos[autos %in% d$chrom[keep & !held]]
keys <- d[,.(landmark,chrom,held)]
keys[,included:=keep]
keys[,ridge_fold:=ifelse(held,NA_character_,chrom)]
keys[,tree_fold:=(match(chrom,training_chr)-1L)%%4L+1L]
print(keys[,.(n=.N),by=.(included,held,tree_fold)])
stopifnot(!any(held & !is.na(keys$tree_fold)),all(!held | d$chrom %in% heldout))
fwrite(keys,file.path(out,"folds.tsv"),sep="\t")
cat(length(models),"ridge sets and",length(tree_names),"tree sets on",sum(keep),"complete sites in",out,"\n")
