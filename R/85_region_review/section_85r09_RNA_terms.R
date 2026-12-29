# 85_region_review/section_85r09_RNA_terms.R
# Does RNA abundance or its response account for information shared with PC1?
# Unit: a nested pair of predictor sets on a common population of 25 kb bins.
# Inputs: 80g terms and 85r01 complete pilot and sex-specific measures.
# Outputs: 85_region_review/tables/{variables.tsv,refit_sets.rds,RNA_roles.tsv}
# Working directory: research/R
# Rscript 85_region_review/section_85r09_RNA_terms.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/standardized_ridge.R")
design <- read_design("raw")
reference <- design$models$all
RNA <- setdiff(reference,design$models$no_RNA)
RNA_changes <- RNA[grepl("(_change|_delta)$",RNA) | RNA %in% c("cov_logfold","cov_act","cov_logact")]
Ub <- c("adult_ub_raw","P12_ub_raw")
PC <- c("adult_change","P13_change")
targets <- c("adult_T","adult_share","all_CAC_diff")
stopifnot(length(RNA)==23L,length(RNA_changes)==10L,
          setequal(Ub,setdiff(reference,design$models$no_histone_U)),
          setequal(PC,setdiff(reference,design$models$no_architecture)))

# 1. Distinguish changes and change-by-level interactions from
# abundance, coverage and neighborhood levels. A response-free RNA
# adjustment can still include levels averaged across genotypes.
roles <- data.frame(field=RNA,role=ifelse(RNA %in% RNA_changes,"change","level"))
print(roles)
write_precise(roles,file.path(region_tables,"RNA_roles.tsv"))

# 2. Keep the other variables identical when adding or subtracting a
# term family. Use the original ordered 80g definitions as the source.
prior <- function(labels) {
  pairs <- design$comparisons
  bind_rows(lapply(labels,function(k) {
    r <- pairs[pairs$model==k, ]
    stopifnot(nrow(r)==1L)
    model_pair(k,design$models[[r$base]],design$models[[r$full]])
  }))
}
primary <- prior(paste0("added_",c("histone_U","U","u","architecture","RNA","K36","activity",
                                    "acetylation","PC","earlyPC")))
for (label in c("no_RNA","RNA_levels")) {
  remove <- if (label=="no_RNA") RNA else RNA_changes
  kept <- setdiff(reference,remove)
  name <- if (label=="no_RNA") "add_RNA_given_PC" else "add_RNA_change_given_RNA_levels"
  primary <- bind_rows(primary,
       model_pair(paste0("add_PC_given_",label),setdiff(kept,PC),kept),
       model_pair(paste0("add_U_given_",label),setdiff(kept,Ub),kept),
       model_pair(name,kept,reference))
}
with_CAC <- c(reference,"all_CAC_diff")
known <- bind_rows(prior(c("added_both_U_after_CAC","added_CAC")),
   model_pair("add_RNA_changes_given_CAC",setdiff(with_CAC,RNA_changes),with_CAC),
   model_pair("add_PC_given_CAC",setdiff(with_CAC,PC),with_CAC))

# 3. Compare the four-male pilot measurements against the female DNA
# outcomes. Retaining both assays but removing control 3139 from WGBS
# alone is different from removing it from both. The optional baseline
# uses only the opposite female control batch.
pilot_choices <- function(no_k36=FALSE,baseline=NULL) {
  fields <- if (no_k36) reference[!grepl("k36",reference,fixed=TRUE)] else reference
  if (!is.null(baseline)) fields <- c(fields,paste0(baseline,c("_T_ctrl","_share_ctrl")))
  fewer <- setdiff(fields,Ub)
  pairs <- bind_rows(model_pair("Ub",fewer,fields),model_pair("PC",setdiff(fields,PC),fields),
                     model_pair("RNA_change",setdiff(fields,RNA_changes),fields))
  extra <- list(pilot_em="emseq_CAC",pilot_wg="wgbs_CAC",pilots=c("emseq_CAC","wgbs_CAC"),
        CC=c("emseq_CC","wgbs_CC"),merged="all_CAC_diff",
        pilots_drop3139=c("emseq_CAC_without3139","wgbs_CAC_without3139"),
        retain_em_drop_wg3139=c("emseq_CAC","wgbs_CAC_without3139"))
  if (no_k36 || !is.null(baseline)) extra <- extra[c("pilots","merged")]
  for (k in names(extra)) {
    add <- extra[[k]]
    pairs <- bind_rows(pairs,model_pair(paste0("Ub_after_",k),c(fewer,add),c(fields,add)),
                       model_pair(paste0(k,"_after_Ub"),fields,c(fields,add)))
  }
  pairs
}

# 4. Every comparison uses one joint panel. The same set of predictors
# can serve several nested comparisons, so fit it once per chromosome.
specification <- function(panel,targets,pairs) {
  keys <- sort(unique(c(pairs$smaller,pairs$larger)),method="radix")
  models <- strsplit(keys,",",fixed=TRUE)
  fields <- sort(unique(unlist(models)),method="radix")
  stopifnot(!any(targets %in% fields),!anyDuplicated(pairs$comparison))
  order <- data.frame(panel,pairs,small_id=match(pairs$smaller,keys),large_id=match(pairs$larger,keys))
  list(panel=panel,targets=targets,fields=fields,models=models,pairs=order)
}
female <- c("F_T","F_share","F1_T","F1_share","F2_T","F2_share")
sets <- list(full=specification("full",targets,primary),
            full_CAC=specification("full_CAC",targets[1:2],known),
            pilot=specification("pilot",female,pilot_choices()),
            pilot_without_k36=specification("pilot_without_k36",female,pilot_choices(TRUE)),
            baseline_F1=specification("pilot_independent_baseline",female[3:4],pilot_choices(baseline="F2")),
            baseline_F2=specification("pilot_independent_baseline",female[5:6],pilot_choices(baseline="F1")))
features <- bind_rows(lapply(sets,function(x) select(x$pairs,panel,comparison,smaller,larger)))
print(count(features,panel))
saveRDS(sets,file.path(region_tables,"refit_sets.rds"))
write_precise(features,file.path(region_tables,"variables.tsv"))
cat(nrow(features),"pairs and",sum(vapply(sets,function(x) length(x$models),1L)),
    "models per chromosome in",region_tables,"\n")
