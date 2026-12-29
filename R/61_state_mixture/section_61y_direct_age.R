# 61_state_mixture/section_61y_direct_age.R
# Does the same program shift from P14 toward P4–7 in differentiating and mature cells?
# Unit: one pair of extreme age-ratio groups evaluated in the adult bulk libraries.
# Inputs: 42b Frank proximity, 61a,b,d loci and counts, 61p balancing, 61w age markers.
# Outputs: 61_state_mixture/tables/age_direct* summaries, observations, profiles and weights.
# Working directory: research/R
# Rscript 61_state_mixture/section_61y_direct_age.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/age_markers.R")
source("61_state_mixture/direct_age.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
atlas <- readRDS("42_lineage/tables/anchors.rds")
stopifnot(all(elements$order==atlas$order))
sites <- eligible_sites(elements,"main")
anchor <- sites$anchor
masks <- list(main=anchor,distal=anchor & elements$primary,
  independent=anchor & is.na(elements$ref_type) & atlas$separate_frank,
  distance_20kb=sites$keep & elements$nearest_target>20000L,
  isolated=anchor & elements$nearby_peak>2000L,visible_buffer=anchor & elements$visible75==651L)
raw <- setNames(lapply(assays,bulk_counts),assays)
technical <- sequence_covariates(elements)
controls <- control_means(relative_signal(raw$end,anchor))
profiles <- setNames(lapply(c("F","M"),function(s)
  relative_signal(readRDS(file.path(out,paste0("profiles_",s,".rds"))),anchor)),c("F","M"))
data.table::setDTthreads(1L)

# 1. Rank the two normal ages against one another. Require a comparable
# amount of total differentiating signal so one group need not simply be brighter.
example <- profiles$F
early <- rowMeans(example[,c("P04diff","P07diff")])
late <- example[,"P14diff"]
score <- (early+.25)/(late+.25)
selected <- age_tails(which(anchor),score)
print(head(data.frame(peak=elements$peak[selected$i],early=early[selected$i],late=late[selected$i],
                      ratio=score[selected$i])))
print(vapply(masks,sum,0))
plans <- direct_plans(masks)
print(plans)

# 2. Retain every site and weight. Only the matched training control
# collections enter the design. Their effects are assessed in the other batch.
weights <- results <- library_values <- normal <- comparisons <- list()
for (train in c("F","M")) {
  test <- unname(held_out[train])
  profile <- profiles[[train]]
  observed <- list()
  for (k in seq_len(nrow(plans))) {
    spec <- plans[k,]
    groups <- age_comparisons[[spec$group]]
    early <- groups[[1]]
    late <- groups[[2]]
    a <- profile_mean(profile,early)
    b <- profile_mean(profile,late)
    index <- which(masks[[spec$region]])
    set <- age_tails(index,(a+spec$floor)/(b+spec$floor),as.integer(length(index)*spec$fraction))
    i <- set$i
    j <- set$j
    fit <- direct_weights(profile,technical,controls[[spec$old]],i,j,early,late,spec$total)
    id <- paste0("direct_",length(weights)+1L)
    weights[[id]] <- list(i=i-1L,j=j-1L,wi=fit$wa,wj=fit$wb)
    meta <- data.frame(fit_id=id,train=train,normal_test=test,region=spec$region,group=spec$group,
      rule=spec$rule,bulk_train=spec$old,bulk_test=spec$test,number=length(i),available=length(index),
      fit$support)
    for (role in c("fit","test")) {
      sex <- if (role=="fit") train else test
      result <- direct_profile(profiles[[sex]],i,j,fit$wa,fit$wb,early,late)
      for (field in names(result$summary)) meta[[paste(role,field,sep="_")]] <- result$summary[[field]]
      normal[[length(normal)+1L]] <- data.frame(result$signal,fit_id=id,role=role)
    }
    full <- spec$region=="main" && spec$rule=="main" && spec$test=="all"
    for (rule in if (full) assays else "end") {
      response <- weighted_atac(elements,raw[[rule]],i,j,fit$wa,fit$wb,spec$test)
      signal <- log2(response$a/response$b)
      results[[length(results)+1L]] <- data.frame(meta,assay=rule,response$summary)
      library_values[[length(library_values)+1L]] <- data.frame(fit_id=id,assay=rule,t(setNames(signal,bulk_names)))
      if (full) observed[[paste(spec$group,rule)]] <- signal
    }
    cat(id,train,spec$group,spec$region,spec$rule,spec$test,length(i),"elements per side\n")
  }

  # 3. Subtract ratios within each animal before estimating a program
  # difference. Include the weaker P4-only versus P7-only comparison.
  for (pair in list(c("P04P07diff","P04P07mat"),c("P04diff","P07diff"))) for (rule in assays) {
    a <- observed[[paste(pair[1],rule)]]
    b <- observed[[paste(pair[2],rule)]]
    comparisons[[length(comparisons)+1L]] <- data.frame(train=train,normal_test=test,assay=rule,
      a=pair[1],b=pair[2],library_effect(a-b))
  }
}
results <- as.data.frame(data.table::rbindlist(results,use.names=TRUE,fill=TRUE))
print(subset(results,assay=="end" & rule=="main" & region=="main" & bulk_test=="all",
             select=c(train,group,test_direct,test_span_other_gc,effect,lo,hi)))
write_precise(results,file.path(out,"age_direct.tsv.gz"))
write_precise(do.call(rbind,library_values),file.path(out,"age_direct_libraries.tsv.gz"))
write_precise(do.call(rbind,normal),file.path(out,"age_direct_profiles.tsv.gz"))
write_precise(do.call(rbind,comparisons),file.path(out,"age_direct_comparisons.tsv"))
saveRDS(weights,file.path(out,"age_direct_weights.rds"))
cat("Saved",length(weights),"age-specific weighted designs to",out,"\n")
