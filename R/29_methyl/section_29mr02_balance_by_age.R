# 29_methyl/section_29mr02_balance_by_age.R
# Could initial chromatin levels explain the separation between these four groups?
# Unit    a summit in a specified age, K36 split and balancing strategy
# Inputs  29mr01 assignments and the 29l1 measurements
# Outputs 29_methyl/tables/ arm means, support, convergence, balance, individual and pooled weights
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr02_balance_by_age.R

library(data.table)
setDTthreads(1L)
source("29_methyl/four_arms.R")
out <- methyl_root
panel <- four_panel("main")
plan <- four_plan()[split==0L]
terms <- c("selected_m","selected_k","checked_m","checked_k","baseline_m","baseline_k",
           "held_control_m","held_control_k","ub_d","ac_d","ub_c","ac_c","hidden","atac_c",
           "initial_rna","window_ctrl")
rules <- c("median","zero")
ages <- c("P63","P78")

# 29mr02.1  Progressively hold additional features fixed ----
# In 'base', balance control K36 and the original common
# features. In 'baseline', add the me1 controls used for
# selection. The disjoint design in 29l1 separates these roles.
initial <- by_collection(panel,plan[1L],ages[1L],"median")$data
added <- second_moments(initial)
shared <- list(raw=character(),base=setdiff(panel$common,"baseline_m"),
               baseline=panel$common,second=c(panel$common,added))
print(shared)
first_fit <- balance(initial,initial$group,shared$baseline,pair_terms$M,pair_terms$K,min_ess=40)
print(head(first_fit$constraints))
print(crossprod(first_fit$weights,as.matrix(initial[,..terms])))

# 29mr02.2  Require support before combining any rotations ----
# Each condition has mass one. In adjusted fits, equalize the
# selected change and its square between the two arms with
# the same M category. Apply the analogous rule for K.
for (rule in rules) {
  prefix <- file.path(out,paste0("methyl_groups_",rule,"_"))
  labels <- readRDS(paste0(prefix,"groups.rds"))
  stopifnot(identical(rownames(labels),panel$d$landmark))
  diagnostics <- failed <- means <- stress <- weights <- list()
  j <- 0L
  for (age in ages) for (i in seq_len(nrow(plan))) {
    choice <- by_collection(panel,plan[i],age,rule)
    x <- choice$data
    j <- j+1L
    stopifnot(all(x$group==labels[,j]),identical(added,second_moments(x)))
    for (method in names(shared)) {
      key <- cbind(method=method,choice$key)
      adjust <- method!="raw"
      fit <- tryCatch(balance(x,x$group,shared[[method]],
                if (adjust) pair_terms$M else character(),
                if (adjust) pair_terms$K else character(),min_ess=40),NoSupport=function(e)e)
      if (inherits(fit,"NoSupport")) {
        failed[[length(failed)+1L]] <- cbind(key,error=conditionMessage(fit))
        next
      }
      w <- fit$weights
      colnames(w) <- four_arms
      weights[[length(weights)+1L]] <- rowSums(w)
      diagnostics[[length(diagnostics)+1L]] <- cbind(key,as.data.table(fit$status))
      observed <- crossprod(w,as.matrix(x[,..terms]))
      counts <- data.table(group=four_arms,raw_n=tabulate(x$group+1L,4L),ess=1/colSums(w^2))
      means[[length(means)+1L]] <- cbind(key,counts,as.data.table(observed))
      if (adjust) {
        z <- fit$constraints
        stress[[length(stress)+1L]] <- cbind(key,raw=max(abs(z$raw)),balance=max(abs(z$matched)),
                                   largest=z$variable[which.max(abs(z$raw))])
      }
    }
    if (i%%12L==0L) cat(rule,age,i,"splits,",length(failed),"failures\n")
  }

  # 29mr02.3  Give each complete set of 36 rotations equal influence ----
  # Per-fit weight and group are stored separately. A missing
  # rotation suppresses the age-specific aggregate for that fit.
  status <- rbindlist(diagnostics,fill=TRUE)
  individual <- do.call(cbind,weights)
  rownames(individual) <- rownames(labels)
  saveRDS(individual,paste0(prefix,"individual.rds"))
  pooled <- list()
  for (strategy in names(shared)) {
    accepted <- list()
    for (age in ages) {
      use <- which(status$assignment==age & status$method==strategy)
      if (length(use)!=36L) next
      index <- status$split[use]+1L+if (age=="P78") 36L else 0L
      w <- vapply(0:3,function(g)rowMeans(individual[,use]*(labels[,index]==g)),numeric(nrow(labels)))
      colnames(w) <- four_arms
      stopifnot(max(abs(colSums(w)-1))<1e-10)
      accepted[[age]] <- w
    }
    if (length(accepted)==2L) accepted$combined <- (accepted$P63+accepted$P78)/2
    for (age in names(accepted))
      pooled[[length(pooled)+1L]] <- cbind(as.data.table(accepted[[age]]),landmark=panel$d$landmark,
                                             method=strategy,nomination=age)
  }
  failures <- if (length(failed)) rbindlist(failed) else
    data.table(method=character(),assignment=character(),split=integer(),error=character())
  print(status[,.(n=.N,minimum_size=min(minimum_ess),max_residual=max(max_smd)),by=method])
  write_precise(status,paste0(prefix,"support.tsv"))
  write_precise(failures,paste0(prefix,"failed.tsv"))
  write_precise(rbindlist(means),paste0(prefix,"means.tsv"))
  write_precise(rbindlist(stress),paste0(prefix,"balance.tsv"))
  write_precise(rbindlist(pooled),paste0(prefix,"weights.tsv.gz"))
}
cat("Saved both threshold rules in",out,"\n")
