# 68_response/section_68nb05_signed_effects.R
# Does greater alignment in normal cerebellum predict a larger local mutant deficit?
# Unit: percentage points of held-out evoC response per scaled strand predictor.
# Inputs: 68nb02 and 68nb04 centered moment matrices.
# Outputs: tables/{phenotype,exact_words}_{effects,individual,reliability,differences,conditioning} and signed_fits.rds.
# Working directory: research/R
# Rscript 68_response/section_68nb05_signed_effects.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/response_models.R")
data.table::setDTthreads(1L)
primary <- readRDS(response_file("phenotype","moments.rds"))
exact <- readRDS(response_file("exact_words","moments.rds"))
pairs <- list(c("gain","loss"),c("gain_both","gain_neither"),c("gain_ac_loss","gain_ac"),
         c("loss_ac_loss","loss_ac"),c("loss_ac_loss","gain_ac_loss"))

# 1. Start at a site of normal gain where K4 and RING are higher.
# Positive adult effects represent *less* deficit when the regional
# mean effect is negative. The two alignment scores enter together.
example <- panel_products(primary,"primary","gain_both")
controls <- response_controls("primary","quality")
one <- fit_response(with_omissions(example$products),controls,alignment)
print(one$separate[["11"]][,c("total_adult_F","total_adult_M")])
print(filter(paired_response(one$average),outcome=="total_adult"))

# 2. Extend the same calculation to alternative controls and samples.
# Local deviations remain the outcome even before covariate adjustment.
# Use the original quality model alone for the restricted site and
# complete sequence branches, which have different information.
for (prefix in c("phenotype","exact_words")) {
  input <- if (prefix=="phenotype") primary else exact
  versions <- if (prefix=="phenotype") c("primary","strict") else "exact"
  effects <- individual <- reliability <- conditioning <- differences <- stored <- list()
  for (version in versions) {
    models <- if (version=="primary") c("none","sequence","screen","chemistry","quality","include_H") else "quality"
    for (group in response_sets) {
      panel <- panel_products(input,version,group)
      blocks <- with_omissions(panel$products)
      for (model in models) {
        info <- data.frame(panel$support,model)
        controls <- response_controls(version,model)
        correlations <- lapply(blocks,function(m)
            t(vapply(m,residual_correlation,numeric(2),controls=controls)))
        reliability[[length(reliability)+1L]] <- data.frame(variable=alignment,
                response_interval(correlations),info[rep(1,2),],row.names=NULL)
        samples <- predictor_sets(version,model)
        for (sample in names(samples)) {
          terms <- samples[[sample]]
          fit <- fit_response(blocks,terms$controls,terms$exposure)
          label <- if (sample=="shift") negative else alignment
          id <- paste(version,group,model,sample,sep=":")
          stored[[id]] <- fit$average
          tags <- data.frame(info,sample)
          conditioning[[id]] <- data.frame(tags,max_condition=fit$condition)
          summary <- paired_response(fit$average,label)
          effects[[id]] <- data.frame(summary,tags[rep(1,nrow(summary)),],row.names=NULL)
          if (sample!="mean") next
          for (key in age_screens) {
            labels <- expand.grid(variable=label,sex=c("F","M"),outcome=responses,stringsAsFactors=FALSE)
            individual[[paste(id,key)]] <- data.frame(labels,value=as.vector(fit$separate[[key]]),
               tags[rep(1,nrow(labels)),],split=key,early_held=3L-as.integer(substr(key,1,1)),
               adult_held=3L-as.integer(substr(key,2,2)),row.names=NULL)
          }
        }
      }
      cat(version,group,panel$support$dyads_min,"to",panel$support$dyads_max,"dyads\n")
    }
    # 3. Pair comparisons across overlapping groups. This estimates
    # a difference of slopes with the same chromosome left out of both.
    for (model in models) for (pair in pairs) {
      keys <- paste(version,pair,model,"mean",sep=":")
      difference <- Map("-",stored[[keys[1]]],stored[[keys[2]]])
      differences[[length(differences)+1L]] <- data.frame(paired_response(difference),
                          version,model,comparison=paste(pair,collapse="_minus_"))
    }
  }
  estimates <- bind_rows(effects)
  print(estimates %>% filter(model=="quality",sample=="mean",variable=="A_align",outcome=="total_adult") %>%
          select(version,group,value,split_min,split_max))
  write_precise(estimates,response_file(prefix,"effects.tsv.gz"))
  write_precise(bind_rows(individual),response_file(prefix,"individual.tsv.gz"))
  write_precise(bind_rows(reliability),response_file(prefix,"reliability.tsv.gz"))
  write_precise(bind_rows(differences),response_file(prefix,"differences.tsv.gz"))
  write_precise(bind_rows(conditioning),response_file(prefix,"conditioning.tsv"))
  saveRDS(stored,response_file(prefix,"signed_fits.rds"))
  cat("Saved",nrow(estimates),"signed",prefix,"associations in",response_tables,"\n")
}
