# 29_methyl/section_29mr12_adjust_k36me3.R
# If H3K36me3 also differs, can its baseline and genotype change be held equal?
# Unit    a population, H3K36me3 adjustment, me1 rotation and K36 rotation
# Inputs  29l2 groups and fits, 29l3 arrays, 29re01 signed component subtraction and 29sp16 normal ranks
# Outputs 29_methyl/tables/ methyl_tri support, contrasts by arm, memberships and pooled weights
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr12_adjust_k36me3.R

library(data.table)
setDTthreads(1L)
source("29_methyl/k36_adjustment.R")
out <- methyl_root
populations <- c("main","genes")
plan <- four_plan()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
columns <- c("selected_m","selected_k","checked_m","checked_k","baseline_m","baseline_k",
             "ub_d","ac_d","held_control_m","held_control_k")
ids <- c("choose_m","choose_k","baseline_k_ids","verify_k")

# 29mr12.1  Examine one rotation with and without extra constraints ----
# Select with one male and one female pair. In the complementary
# design the added control and change use the baseline pair of
# each sex. The animals set aside for verification stay unused.
example <- tri_inputs("main")
panel <- example$panel
first <- group_features(panel$d,panel$m,panel$k,plan[1L])
adjusted <- tri_features(example,first,"both")
print(first$keys)
print(setdiff(adjusted$terms,panel$common))
print(adjusted$data[1:3,.(landmark,group,preexisting,delta_tri)])
fit <- balance(adjusted$data,adjusted$data$group,adjusted$terms,pair_terms$M,pair_terms$K,min_ess=40)
readouts <- tri_readouts(example,first$keys)
print(crossprod(fit$weights,as.matrix(readouts)))

# 29mr12.2  Check the primary assignment before challenging it ----
# Use the primary 29l2 memberships for every adjustment. A
# public profile absent from a position would drop that position
# after classification. A component residual can be negative.
for (population in populations) {
  model <- tri_inputs(population)
  panel <- model$panel
  minimum <- if (population=="genes") 20 else 40
  initial <- file.path(group_root,paste0("methyl_disjoint_",population,"_"))
  primary <- fread(paste0(initial,"assignments.tsv.gz"),dec=".",colClasses=list(character=ids))
  classes <- readRDS(paste0(initial,"groups.rds"))
  stopifnot(identical(panel$d$landmark,rownames(classes)))
  cat(population,sum(is.finite(model$public)),"sites with P21 in",nrow(panel$d),"\n")
  for (i in which(plan$fold==0L)) {
    assignment <- group_features(panel$d,panel$m,panel$k,plan[i])
    x <- assignment$data
    control <- balance(x,x$group,panel$common,pair_terms$M,pair_terms$K,min_ess=minimum)
    before <- primary[split==plan$split[i] & fold==0L][match(four_arms,group)]
    stopifnot(max(abs(crossprod(control$weights,as.matrix(x[,..columns]))-as.matrix(before[,..columns])))<1e-8,
         max(abs(1/colSums(control$weights^2)-before$ess))<1e-7)
  }

  # 29mr12.3  Solve one fit for each set of constraints ----
  # The two positions with the same M assignment are still
  # balanced on both moments of its choosing response, and
  # similarly for K. Record unsupported fits by name.
  fit_rotation <- function(i) {
    choice <- group_features(panel$d,panel$m,panel$k,plan[i])
    x <- choice$data
    stopifnot(all(x$group==classes[,i]))
    probes <- tri_readouts(model,plan[i],suite=="public")
    measures <- as.matrix(cbind(x[,..columns],probes,panel$follow))
    stopifnot(!anyDuplicated(colnames(measures)))
    results <- list()
    for (kind in k36_tests[[suite]]) {
      extended <- tri_features(model,choice,kind)
      use <- extended$use
      frame <- extended$data
      key <- cbind(kind=kind,choice$keys)
      fit <- tryCatch(balance(frame,frame$group,extended$terms,pair_terms$M,pair_terms$K,min_ess=minimum),
                NoSupport=function(e)e)
      if (inherits(fit,"NoSupport")) {
        results[[kind]] <- list(failed=cbind(key,why=conditionMessage(fit)))
        next
      }
      stopifnot(all(is.finite(measures[use,])))
      w <- matrix(0,nrow(x),4L)
      w[use,] <- fit$weights
      levels <- as.data.table(crossprod(fit$weights,measures[use,]))
      size <- data.table(arm=four_arms,n=colSums(w>0),effective=1/colSums(w^2))
      results[[kind]] <- list(summary=cbind(key,as.data.table(fit$status)),
         outcomes=cbind(key,size,levels),mass=rowSums(w))
    }
    results
  }

  # 29mr12.4  Compare all six, two unused strata, normal P21 and subtraction ----
  # Pool only when every one of the 288 rotations succeeds.
  # The age-specific signal subtractions leave the original
  # response groups fixed. Save all weights, including zeros.
  for (suite in names(k36_tests)) {
    prefix <- file.path(out,paste0("methyl_tri_",population,"_",suite,"_"))
    results <- parallel::mclapply(seq_len(nrow(plan)),fit_rotation,mc.cores=workers)
    if (any(vapply(results,inherits,TRUE,"try-error"))) stop("Inspect ",population," ",suite)
    results <- do.call(c,results)
    failures <- rbindlist(lapply(results,"[[","failed"))
    if (!nrow(failures)) failures <- data.table(kind=character(),split=integer(),fold=integer(),why=character())
    diagnostics <- rbindlist(lapply(results,"[[","summary"))
    means <- rbindlist(lapply(results,"[[","outcomes"))
    stopifnot(nrow(diagnostics)+nrow(failures)==length(k36_tests[[suite]])*nrow(plan))
    write_precise(failures,paste0(prefix,"unsupported.tsv"))
    if (!nrow(diagnostics)) next
    individual <- do.call(cbind,lapply(results,"[[","mass"))
    rownames(individual) <- rownames(classes)
    pooled <- list()
    for (mode in k36_tests[[suite]]) {
      j <- which(diagnostics$kind==mode)
      if (length(j)!=nrow(plan)) next
      stopifnot(all(diagnostics$split[j]==plan$split),all(diagnostics$fold[j]==plan$fold))
      # Add in the primary rotation order. A longer accumulator
      # here alone can turn an unchanged fit into a tiny contrast.
      w <- vapply(0:3,function(g) {
        arms <- as.data.table(individual[,j]*(classes==g))
        Reduce("+",as.list(arms))/length(j)
      },numeric(nrow(classes)))
      colnames(w) <- four_arms
      stopifnot(max(abs(colSums(w)-1))<1e-9)
      pooled[[mode]] <- cbind(as.data.table(w),landmark=panel$d$landmark,kind=mode)
    }
    write_precise(diagnostics,paste0(prefix,"checks.tsv.gz"))
    write_precise(means,paste0(prefix,"arms.tsv.gz"))
    saveRDS(individual,paste0(prefix,"individual.rds"))
    if (length(pooled)) write_precise(rbindlist(pooled),paste0(prefix,"weights.tsv.gz"))
    cat(population,suite,nrow(failures),"unsupported\n")
    print(diagnostics[,.(fits=.N,minimum=min(minimum_ess),largest=max(max_smd)),by=kind])
  }
}
cat("Saved H3K36me3 adjustment results in",out,"\n")
