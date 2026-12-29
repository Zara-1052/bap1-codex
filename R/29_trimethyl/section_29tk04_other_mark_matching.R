# 29_trimethyl/section_29tk04_other_mark_matching.R
# Can we compare K36me2 extrema after matching H3K36me3 on other animals?
# Unit    a gene's high and low internal blocks in a sex-balanced split, with one mass for the pair
# Inputs  29tk02 signed profiles and 29c15–17 library values, block nominations and earlier assignments
# Outputs 29_trimethyl/tables/ within-gene split memberships, weights and support
# From research/R in mariner_env run
# Rscript 29_trimethyl/section_29tk04_other_mark_matching.R

library(data.table)
setDTthreads(1L)
source("29_coding/weighted_orientation.R")
out <- "29_trimethyl/tables"
tri <- readRDS(file.path(out,"blocks_profiles.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
plans <- k36_roles()
adjustments <- c("none","baseline","change","all_pairs")
rules <- function(stage) {
  joint <- if (stage=="initial") "both" else "complete"
  rbind(data.table(rule="sequence",baseline="none",adjust=adjustments,profile="intact"),
        rbindlist(lapply(c("A","B"),function(label)
            data.table(rule=joint,baseline=label,adjust=c(adjustments,"change","all_pairs"),
                       profile=c(rep("intact",4L),label,label)))))
}

# 29tk04.1  Extend the sequence and combined adjustment sets ----
# 'baseline' uses two other control K36me3 libraries. 'change'
# adds the genotype change in those pairs. 'all_pairs' also
# uses the validation animals and cannot test independent replication.
design <- function(d,choice,spec,plan,markers) {
  fields <- c("midpoint","GC","CG","hidden","unresolved","bp","first","last")
  if (spec$baseline!="none") {
    fields <- c(fields,paste0(c("early_ctrl_","adult_ctrl_"),spec$baseline))
    for (mark in markers) fields <- c(fields,paste0(mark,c("_ctrl","_effect")))
  }
  x <- features(d,fields,choice$control)
  if (spec$adjust=="none") return(x)
  z <- tri$values[[spec$profile]]
  i <- if (spec$adjust=="all_pairs") 1:6 else plan$control
  base <- rowMeans(z[,i])
  x <- cbind(x,tri_baseline=base,tri_baseline_sq=base^2)
  if (spec$adjust!="baseline") {
    change <- rowMeans(z[,6L+i])-base
    x <- cbind(x,tri_response=change,tri_response_sq=change^2)
  }
  x
}

# 29tk04.2  Match the orientation of the selected pair ----
# Within a split the same two blocks must be used in all
# sensitivity fits. Fit the balancing model on near-minus-far
# covariates. Then check high-minus-low effects on withheld pairs.
one_split <- function(i) {
  plan <- plans[[i]]
  choice <- nominate_blocks(data,"internal","k36",i)
  h <- choice$pair$h
  l <- choice$pair$l
  stopifnot(length(h)==1451L,length(l)==1451L)
  assignments <- support <- failures <- list()
  for (j in seq_len(nrow(specs))) {
    spec <- specs[j]
    stamp <- cbind(choice$header,spec)
    x <- design(d,choice,spec,plan,markers)
    fit <- tryCatch(orientation_summary(d,choice$pair,x),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      failures[[j]] <- cbind(stamp,reason=conditionMessage(fit))
      next
    }
    w <- fit$weights
    signed <- w[,1]-w[,2]
    gap <- function(value) sum(signed*value)
    z <- tri$values[[spec$profile]]
    base <- z[,1:6]
    difference <- z[,7:12]-base
    check <- plan$checked
    stats <- cbind(stamp,fit$info,assigned_gap=gap(choice$assigned),k36_validation=gap(choice$validation),
            tri_control_validation=gap(rowMeans(base[,check])),tri_validation=gap(rowMeans(difference[,check])),
            tri_control_base=gap(rowMeans(base[,plan$control])),tri_base=gap(rowMeans(difference[,plan$control])),
            tri_control_all=gap(rowMeans(base)),tri_all=gap(rowMeans(difference)))
    if (spec$adjust %in% c("baseline","change")) stopifnot(abs(stats$tri_control_base)<1e-7)
    if (spec$adjust=="change") stopifnot(abs(stats$tri_base)<1e-7)
    if (spec$adjust=="all_pairs") stopifnot(abs(stats$tri_all)<1e-7)
    support[[j]] <- stats
    assignments[[j]] <- list(h=h,l=l,mass=w[h,1L],terms=colnames(x))
  }
  list(fits=assignments,support=rbindlist(support),failed=rbindlist(failures))
}

# 29tk04.3  Require complete rotations before pooling ----
for (stage in c("initial","all")) {
  specs <- rules(stage)
  markers <- if (stage=="initial") c("me1","ac") else c("me1","ac","ub","normal")
  folder <- if (stage=="initial") study_tables else file.path(study_tables,"extension")
  data <- readRDS(file.path(folder,paste0("profiles_",stage,"_map30.rds")))
  d <- data$blocks
  stopifnot(all(d$block==tri$features$block),identical(d$id,tri$features$id))
  result <- parallel::mclapply(seq_along(plans),one_split,mc.cores=workers)
  if (any(vapply(result,inherits,TRUE,"try-error"))) stop("Inspect ",stage," assignments")
  support <- rbindlist(lapply(result,"[[","support"))
  failures <- rbindlist(lapply(result,"[[","failed"))
  if (!nrow(failures)) failures <- data.table(rule=character(),baseline=character(),adjust=character(),
                                    profile=character(),reason=character())
  stopifnot(nrow(support)+nrow(failures)==36L*nrow(specs))
  print(support[,.(fits=.N,min_effective=min(ess),validation=mean(tri_validation)),by=.(rule,baseline,adjust,profile)])
  prefix <- file.path(out,paste0("tri_within_",stage,"_"))
  write_precise(support,paste0(prefix,"support.tsv.gz"))
  write_precise(failures,paste0(prefix,"failed.tsv"))
  saveRDS(list(specs=specs,assignments=lapply(result,"[[","fits")),paste0(prefix,"fits.rds"))
}
cat("Saved both assignment panels in",out,"\n")
