# 29_methyl/section_29mr14_check_matching.R
# How far apart are the chosen and held methylation responses under each adjustment?
# Unit    one adjustment across all 288 fits of each population
# Inputs  29mr12 fitted diagnostics, split assignments and pooled weights, 29mr07 fixed keys
# Outputs 29_methyl/tables/ methyl_tri_contrasts.tsv and per-adjustment support diagnostics
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr14_check_matching.R

library(data.table)
setDTthreads(1L)
source("29_methyl/k36_adjustment.R")
source("29_methyl/outcomes.R")
out <- methyl_root
ids <- c("choose_m","choose_k","baseline_k_ids","verify_k")
fields <- c("selected_m","selected_k","checked_m","checked_k","baseline_m","baseline_k",
            "ub_d","ac_d","tri_check_control","tri_check_delta","tri_mean_control","tri_mean_change")
balanced <- list(control="tri_base",both=c("tri_base","tri_delta"),control_all="tri_mean_control",
                 both_all=c("tri_mean_control","tri_mean_change"),public_tri="p21")
support <- differences <- list()
plan <- four_plan()

# 29mr14.1  Verify the complete rotations before averaging ----
# Every assay preparation has one role in a rotation. Some
# adjustments reuse the full set only for the additional mark.
for (i in seq_len(nrow(plan))) {
  k <- c(pair_ids(plan$choose_k[i]),pair_ids(plan$baseline_k_ids[i]),pair_ids(plan$verify_k[i]))
  m <- c(pair_ids(plan$choose_m[i]),plan$baseline_m_id[i],plan$verify_m[i])
  stopifnot(identical(sort(k),1:6),identical(sort(m),1:4))
}
for (population in c("main","genes")) {
  key <- readRDS(file.path(out,paste0("assays_",population,".rds")))$key
  minimum <- if (population=="genes") 20 else 40
  for (suite in names(k36_tests)) {
    prefix <- file.path(out,paste0("methyl_tri_",population,"_",suite,"_"))
    weights <- tri_weights(population,suite)
    diagnostics <- fread(paste0(prefix,"checks.tsv.gz"),dec=".",colClasses=list(character=ids))
    failed <- fread(paste0(prefix,"unsupported.tsv"))
    arms <- fread(paste0(prefix,"arms.tsv.gz"),dec=".",colClasses=list(character=ids))
    stopifnot(nrow(diagnostics)+nrow(failed)==288L*length(k36_tests[[suite]]),
        all(diagnostics$converged),!anyDuplicated(diagnostics,by=c("kind","split","fold")))
    eligible <- diagnostics[,.N,by=kind][N==288L,kind]
    stopifnot(setequal(eligible,unique(weights[!startsWith(kind,"intact_"),kind])))

    # 29mr14.2  Compare effective sample size and numerical balance ----
    # The unaltered references in a subtraction comparison
    # reuse the all-six fit. They add no optimization trials.
    for (method in sort(unique(weights$kind))) {
      stamp <- data.table(population,suite,kind=method)
      w <- arm_weights(weights[kind==method],key$landmark)
      if (method=="public_subset") stopifnot(max(abs(w-arm_weights(key,key$landmark)))<1e-12)
      if (!method %in% eligible) {
        support[[length(support)+1L]] <- cbind(stamp,fits=0L)
        next
      }
      z <- diagnostics[kind==method][order(split,fold)]
      x <- arms[kind==method]
      stopifnot(min(z$minimum_ess)>=minimum,max(z$max_smd)<1e-6,max(z$final_gradient)<1e-8,
                nrow(x)==4L*nrow(z),!anyDuplicated(x,by=c("split","fold","arm")))
      for (field in names(plan)) stopifnot(all(z[[field]]==plan[[field]]))
      keys <- c("split","fold",ids,"verify_m","baseline_m_id")
      stopifnot(nrow(unique(x[,..keys]))==288L)
      measures <- data.table(fits=nrow(z),bfgs_precision_stops=sum(!z$bfgs_success),
          min_ess=min(z$minimum_ess),max_smd=max(z$max_smd),max_final_gradient=max(z$final_gradient),
          max_weight_change=max(z$max_weight_change),min_avg_ess=min(1/colSums(w^2)))
      support[[length(support)+1L]] <- cbind(stamp,measures)

      # 29mr14.3  Distinguish the balanced measurements from checks ----
      # Each rotation matches baseline H3K27me1 and H3K36me2.
      # A held-out H3K36me3 response can still differ.
      middle <- x[,lapply(.SD,mean),by=arm,.SDcols=fields][match(four_arms,arm)]
      for (field in c("baseline_m","baseline_k","ub_d","ac_d")) {
        stopifnot(diff(range(middle[[field]]))<1e-7)
      }
      for (field in balanced[[method]]) {
        gap <- x[,.(gap=diff(range(get(field)))),by=.(split,fold)]
        stopifnot(max(gap$gap)<1e-7)
      }
      y <- four_comparisons[primary_comparisons,]%*%as.matrix(middle[,..fields])
      differences[[length(differences)+1L]] <- cbind(stamp,contrast=primary_comparisons,as.data.table(y))
    }
  }
}
statistics <- rbindlist(support,fill=TRUE)
changes <- rbindlist(differences)
print(statistics[fits>0L,.(fits=sum(fits),min_ess=min(min_ess),max_smd=max(max_smd)),by=population])
print(changes[population=="genes" & contrast=="lowM_highK_minus_highM_lowK",
       .(kind,checked_m,checked_k,tri_check_delta,tri_mean_change)])
write_precise(statistics,file.path(out,"third_mark_support.tsv"))
write_precise(changes,file.path(out,"methyl_tri_contrasts.tsv"))
cat("Saved",nrow(changes),"held marker contrasts in",out,"\n")
