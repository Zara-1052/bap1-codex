# 27_esc/section_27j_select_changes.R
# Which active mESC windows acquired relatively higher or lower H3K36me2?
# Unit: a window selected on one ChIP pair and checked on the other.
# Inputs: 27f fixed regions, 27g counts and 27i scale factors.
# Outputs: tables/selection/ per-window assignments and weights, omitted
# fits, covariate balances and independent-pair estimates.
# Optional results after 27x1 go to tables/thirteen with BAP1_CONWAY_COVERAGE=13.
# Working directory: research/R
# Rscript 27_esc/section_27j_select_changes.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("29_polycomb/overlap_weights.R")
source("27_esc/esc_assignments.R")
# The reported series used 14 profiles. The 27x1 contingency has
# 13 measured profiles, of which 12 belong to complete pairs.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
metadata <- file.path(root, "calibration/ev_metadata.rds")
out <- file.path(root,"selection")
dir.create(out,showWarnings=FALSE)
plans <- data.table(width=c(50L,25L,100L,50L),mode=c("all","all","all","distinct"))
primary <- esc_panel(50L, metadata=metadata)

# 27j.1  Begin with independent WT-active sites and the upper ub response ----
# Estimate the ub median on the 14 development chromosomes. Apply that
# fixed threshold to all chromosomes. These observations were chosen
# before measuring a difference in the H3K27me3 outcome.
sites <- primary$sites
gain <- rowMeans(esc_change(primary,"ub"))
cutoff <- median(gain[sites$active & !sites$held])
eligible <- sites$active & gain>=cutoff
cat(sum(sites$active),"active and",sum(eligible),"at or above",cutoff,"log2 ub change\n")
change <- esc_change(primary,"di")
limits <- quantile(change[eligible,1L],c(.25,.75))
upper <- eligible & change[,1L]>=limits[2L]
lower <- eligible & change[,1L]<=limits[1L]
assignment <- sites[,.(row,chrom,start,end,held,active)]
assignment[,`:=`(ub_change=gain,k36_pair1=change[,1L],k36_pair2=change[,2L],
              selected=fcase(upper,"higher",lower,"lower",!eligible,"ineligible",default="middle"))]
print(assignment[,.(n=.N),by=selected])
write_precise(assignment,file.path(out,"first_assignment.tsv.gz"))

# 27j.2  Compare only sites with support in both weighted groups ----
# Match sequence, annotations, chromosome, ub levels and their log
# transforms using an unpenalized logit. The reciprocal probabilities
# target the region where the two groups overlap. Each arm sums to one.
x <- esc_design(primary,"local",1L)
selection <- upper | lower
example <- overlap_weights(upper[selection],x[selection,,drop=FALSE])
print(head(example$balance,10L))
contrast <- example$high-example$low
cat("Selected H3K36me2 contrast",sum(contrast*change[selection,1L]),
    "independent second pair",sum(contrast*change[selection,2L]),"\n")
write_precise(data.table(row=sites$row[selection],high=example$high,low=example$low,
                        as.data.frame(x[selection,,drop=FALSE])),file.path(out,"first_design.tsv.gz"))

# 27j.3  Reverse the selecting pair, change resolution and test controls ----
# Retain both original assignments. A paired comparison uses their
# arithmetic mean only if all required fits meet the support criterion.
for (id in seq_len(nrow(plans))) {
  width <- plans$width[id]
  mode <- plans$mode[id]
  panel <- if (id==1L) primary else esc_panel(width,mode,metadata=metadata)
  prefix <- file.path(out,paste0("conway_ev_",width,"_",mode,"_"))
  populations <- esc_choices(panel)
  if (id==1L) stopifnot(identical(populations$active_upper,eligible))
  response <- esc_scores(panel)
  tests <- esc_tests(width,mode)
  write_precise(cbind(panel$sites[,.(chrom,start,end)],populations),paste0(prefix,"populations.tsv.gz"))
  saveRDS(response,paste0(prefix,"k36_scores.rds"))
  used <- coefficients <- inputs <- unavailable <- valid <- list()
  for (i in seq_len(nrow(tests))) {
    test <- tests[i]
    mask <- populations[[test$selection]]
    key <- data.table(phase="ev",width,mode,selection=test$selection,model=test$model)
    splits <- list()
    for (j in seq_len(test$required)) {
      result <- tryCatch(fit_esc(panel,mask,response[[test$setting]],test$method,j),
                         BalanceFailure=function(e)e)
      name <- paste(test$selection,test$model,j)
      if (inherits(result,"BalanceFailure")) {
        unavailable[[name]] <- cbind(key,split=j,reason=conditionMessage(result))
        next
      }
      used[[name]] <- cbind(key,result$info)
      inputs[[name]] <- cbind(key,split=j,result$selected)
      if (nrow(result$balance)) {
        bal <- as.data.table(result$balance)
        bal[,retained:=feature %in% result$kept]
        coefficients[[name]] <- cbind(key,split=j,iterations=result$iterations,bal)
      }
      splits[[j]] <- result$weights
    }
    if (length(splits)==test$required && !any(vapply(splits,is.null,TRUE))) {
      pooled <- Reduce("+",splits)/test$required
      valid[[paste(test$selection,test$model)]] <- list(key=key,weights=pooled)
    }
  }
  support <- rbindlist(used)
  all_weights <- rbindlist(inputs)
  weights <- all_weights[,.(row,high,low,phase,width,mode,selection,model,split)]
  main <- weights[model=="local" & selection %in% c("active_upper","intergenic_upper")]
  failed <- if(length(unavailable)) rbindlist(unavailable) else data.table(selection=character(),
                          model=character(),split=integer(),reason=character())
  print(support[model=="local",.(width,mode,selection,split,n,upper,lower,
                 effective=round(ess_high),selected=selection_contrast,checked=get("repeat"))])
  write_precise(main,paste0(prefix,"sites.tsv.gz"))
  write_precise(weights,paste0(prefix,"all_weights.tsv.gz"))
  write_precise(failed,paste0(prefix,"unsupported.tsv"))
  write_precise(all_weights,paste0(prefix,"eligibility.tsv.gz"))
  write_precise(rbindlist(coefficients),paste0(prefix,"balance.tsv.gz"))
  write_precise(support,paste0(prefix,"assignments.tsv"))
  saveRDS(valid,paste0(prefix,"averages.rds"))
}
cat("Saved assignments and balance checks in",out,"\n")
