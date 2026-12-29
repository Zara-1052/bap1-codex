# 29_polycomb/section_29l2_disjoint_weights.R
# Can we match baseline chromatin across all four response groups?
# Unit: a summit in one of 288 disjoint selection and assessment schemes.
# Inputs: 29l1 cohort matrices, variable lists and assignment plan.
# Outputs: per-assignment diagnostic and outcome tables, weights pooled
# within each me1 split and across the accepted assignments.
# Working directory: research/R
# Rscript 29_polycomb/section_29l2_disjoint_weights.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("29_polycomb/cross_design.R")
source("29_polycomb/four_groups.R")
root <- file.path("29_polycomb/tables/four_groups",if(nzchar(Sys.getenv("BAP1_POLYCOMB_PANEL"))) "connected" else "retained")
plan <- fread(file.path(root,"plan.tsv"),dec=".",colClasses=list(character=c("choose_m","choose_k","baseline_k_ids","verify_k")))
populations <- c("main","genes","control_A","control_B")
which_set <- Sys.getenv("BAP1_POLYCOMB_GROUPS")
if (nzchar(which_set)) populations <- strsplit(which_set,",",fixed=TRUE)[[1L]]
check <- c("selected_m","selected_m_sq","selected_k","selected_k_sq","baseline_m","baseline_k",
           "checked_m","checked_k","held_control_m","held_control_k","assignment_control_m","ub_d","ac_d","hidden")
within_m <- c("selected_m","selected_m_sq")
within_k <- c("selected_k","selected_k_sq")

# 29l2.1  Inspect the first four-group assignment before averaging ----
# Balance every common feature across all four groups, and the selected
# me1 response within each me1 level. Require the analogous constraint
# within each K36 level. This keeps the size of one mark's response
# comparable when testing the other.
example <- readRDS(file.path(root,"main.rds"))
initial <- group_features(example$d,example$m,example$k,plan[1L])
print(initial$keys)
print(initial$data[,.(n=.N,me1=mean(selected_m),k36=mean(selected_k)),by=group])
print(direct_test(initial$data,initial$data$group))
fit <- balance(initial$data,initial$data$group,example$common,within_m,within_k,min_ess=40)
print(head(fit$constraints))
print(1/colSums(fit$weights^2))

# 29l2.2  Carry one fitted distribution into the held-out measurements ----
# A fitting failure removes a complete assignment. Store its group
# membership and reason. An excluded observation never becomes a zero
# measured outcome. A zero weight only means the site is in another arm.
for (population in populations) {
  panel <- readRDS(file.path(root,paste0(population,".rds")))
  minimum <- if (population=="genes") 20 else 40
  prefix <- file.path(root,paste0("methyl_disjoint_",population,"_"))
  diagnostics <- results <- failures <- constraints <- list()
  classes <- matrix(NA_integer_,nrow(panel$d),nrow(plan),dimnames=list(panel$d$landmark,NULL))
  weights <- vector("list",nrow(plan))
  for (i in seq_len(nrow(plan))) {
    choice <- group_features(panel$d,panel$m,panel$k,plan[i])
    x <- choice$data
    classes[,i] <- x$group
    fit <- tryCatch(balance(x,x$group,panel$common,within_m,within_k,min_ess=minimum),
                    NoSupport=function(e)e)
    if (inherits(fit,"NoSupport")) {
      failures[[as.character(i)]] <- cbind(choice$keys,error=conditionMessage(fit))
      next
    }
    w <- fit$weights
    colnames(w) <- panel$arms
    readouts <- as.matrix(cbind(x[,..check],panel$follow))
    stopifnot(!anyDuplicated(colnames(readouts)),all(is.finite(readouts)))
    observed <- as.data.table(crossprod(w,readouts))
    diagnostics[[as.character(i)]] <- cbind(choice$keys,as.data.table(fit$status))
    results[[as.character(i)]] <- cbind(choice$keys,
       data.table(group=panel$arms,n=tabulate(x$group+1L,nbins=4L),ess=1/colSums(w^2)),observed)
    constraints[[as.character(i)]] <- cbind(plan[i,.(split,fold)],as.data.table(fit$constraints))
    weights[[i]] <- w
    if (plan$fold[i]==35L) cat(format(Sys.time()),population,"me1 split",plan$split[i],
                       length(diagnostics),"accepted and",length(failures),"unsupported\n")
  }
  reasons <- if (length(failures)) rbindlist(failures) else data.table(split=integer(),fold=integer(),error=character())
  write_precise(reasons,paste0(prefix,"unsupported.tsv"))
  saveRDS(classes,paste0(prefix,"groups.rds"))
  stopifnot(length(diagnostics)+nrow(reasons)==nrow(plan))
  if (!length(diagnostics)) next

  # 29l2.3  Pool with one vote per supported assignment ----
  # The pooled row is split −1. A site can enter several weighted arms
  # across rotations despite belonging to exactly one group in each fit.
  retained <- which(!vapply(weights,is.null,TRUE))
  summaries <- list()
  for (s in c(-1L,sort(unique(plan$split[retained])))) {
    use <- if(s<0L) retained else retained[plan$split[retained]==s]
    average <- Reduce("+",weights[use])/length(use)
    stopifnot(max(abs(colSums(average)-1))<1e-10)
    summaries[[as.character(s)]] <- cbind(as.data.table(average),landmark=panel$d$landmark,split=s,used=length(use))
  }
  write_precise(rbindlist(results),paste0(prefix,"assignments.tsv.gz"))
  write_precise(rbindlist(diagnostics),paste0(prefix,"balance.tsv"))
  write_precise(rbindlist(constraints),paste0(prefix,"constraints.tsv.gz"))
  write_precise(rbindlist(summaries),paste0(prefix,"weights.tsv.gz"))
  cat(population,"maximum imbalance",max(rbindlist(diagnostics)$max_smd),
      "minimum effective size",min(rbindlist(diagnostics)$minimum_ess),"\n")
}
cat("Saved disjoint measurements and pooled weights in",root,"\n")
