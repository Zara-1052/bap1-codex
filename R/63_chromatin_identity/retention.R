# 63_chromatin_identity/retention.R
# In a 2 x 2 table the test library supplies the first row.
# Columns are Bap1 core fragments and flank fragments. The sample
# odds ratio is the ratio of those two rates. The interval conditions
# on all four margins so uncertainty in the reference also contributes.
retained_odds <- function(a,b,c,d,conditional=FALSE) {
  if (b==0 || c==0 || d==0) return(c(estimate=NA_real_,lo=NA_real_,hi=NA_real_))
  odds <- (a/b)/(c/d)
  # Under a specified odds ratio, Pr(core=x | margins) is proportional
  # to choose(a+c,x) choose(b+d,a+b-x) odds^x. Subtract a constant
  # before exponentiating to retain precision even for large tables.
  x <- seq.int(max(0L,a-d),min(a+b,a+c))
  base <- lchoose(a+c,x)+lchoose(b+d,a+b-x)
  mass <- function(log_odds) {
    scores <- base+(x-a)*log_odds
    w <- exp(scores-max(scores))
    w/sum(w)
  }
  root <- function(f) exp(stats::uniroot(f,c(-50,50),tol=1e-13)$root)
  lo <- if (a==min(x)) 0 else root(function(z) sum(mass(z)[x>=a])-.025)
  hi <- if (a==max(x)) Inf else root(function(z) sum(mass(z)[x<=a])-.025)
  # The separate RING1B pooled analysis used the conditional maximum
  # likelihood point estimate. Keep the ordinary rate ratio elsewhere.
  if (conditional) {
    odds <- if (a==min(x)) 0 else if (a==max(x)) Inf else root(function(z) sum((x-a)*mass(z)))
  }
  c(estimate=odds,lo=lo,hi=hi)
}

# These interval thresholds were specified before the full results.
# In a sparse library the interval may include both target levels.
retention_state <- function(lo,hi) {
  ifelse(is.na(lo),"no_reference",
    ifelse(hi<.8,ifelse(lo<=.45,"deleted","partial"),
                  ifelse(lo>.45,"intact","unresolved")))
}

# Return the numerator, denominator and pooled reference for each
# library, each flank and each comparison. A library never enters its
# own reference. A flag affects membership, never the target counts.
reference_totals <- function(d,excluded,raw=FALSE) {
  control <- d$label %in% c("ctrl","wt_dev")
  mutant <- d$label=="mut"
  eligible <- !d$library %in% excluded
  values <- if (raw) d[c("raw_core","raw_Ldist","raw_prom","raw_R")] else d[c("core","Ldist","prom","R")]
  names(values) <- c("core","Ldist","prom","R")
  a <- values$Ldist+values$prom+values$R
  b <- values$Ldist+values$R
  pool <- function(field,ref) {
    included <- ifelse(eligible & ref,field,0)
    ave(included,d$group,FUN=sum)-included
  }
  totals <- data.frame(library=d$library,core=values$core,A=a,B=b,
    n_ref=pool(rep(1,nrow(d)),control),core_ref=pool(values$core,control),
    flankA_ref=pool(a,control),flankB_ref=pool(b,control),
    n_mut=pool(rep(1,nrow(d)),mutant),core_mut=pool(values$core,mutant),
    flankA_mut=pool(a,mutant),flankB_mut=pool(b,mutant))
  totals
}

# Divide the four counts *after* pooling and round to nearest even
# for the dispersion-two sensitivity. No correction enters the primary fit.
compare_reference <- function(totals,flank,reference="ref",phi=1) {
  first <- round(totals$core/phi)
  second <- round(totals[[flank]]/phi)
  third <- round(totals[[paste0("core_",reference)]]/phi)
  fourth <- round(totals[[paste0("flank",flank,"_",reference)]]/phi)
  t(vapply(seq_len(nrow(totals)),function(i)
    retained_odds(first[i],second[i],third[i],fourth[i]),numeric(3)))
}

# The two-reference classifier is exploratory. Require the same
# class with and without the shared Phf7 promoter.
reference_class <- function(lo,hi,mut_lo,mut_hi) {
  ifelse(is.na(lo) | is.na(mut_lo),"no_reference",
    ifelse(hi<1 & mut_lo>1,"between",
    ifelse(hi<1,ifelse(mut_hi<1,"below_mutants","mutant_level"),
    ifelse(mut_lo>1,ifelse(lo>1,"above_controls","control_level"),"unresolved"))))
}
retention_by_library <- function(d,excluded,phi=1,raw=FALSE) {
  totals <- reference_totals(d,excluded,raw)
  fit <- data.frame(core_ref=totals$core_ref,flankA_ref=totals$flankA_ref,flankB_ref=totals$flankB_ref,
                    n_refA=totals$n_ref,n_refB=totals$n_ref)
  for (flank in c("A","B")) {
    ctrl <- compare_reference(totals,flank,"ref",phi)
    fit[paste0("ret",flank,c("","_lo","_hi"))] <- as.data.frame(ctrl)
    fit[[paste0("state",flank)]] <- retention_state(ctrl[,"lo"],ctrl[,"hi"])
    if (raw) next
    mut <- compare_reference(totals,flank,"mut",phi)
    fit[paste0("vsM",flank,c("","_lo","_hi"))] <- as.data.frame(mut)
    fit[[paste0("class2",flank)]] <- reference_class(ctrl[,"lo"],ctrl[,"hi"],mut[,"lo"],mut[,"hi"])
  }
  if (!raw) fit$class2 <- ifelse(fit$class2A==fit$class2B,fit$class2B,"flanks_disagree")
  fit
}

# The mark-level comparison differs from the individual tests.
# Both arms drop excluded libraries, and neither uses a leave-one-out step.
pooled_marks <- function(d,excluded) {
  keep <- d[!d$library %in% excluded,]
  groups <- sort(unique(keep$group),method="radix")
  do.call(rbind,lapply(groups,function(group) {
    controls <- keep[keep$group==group & keep$label=="ctrl",]
    mutants <- keep[keep$group==group & keep$label=="mut",]
    if (nrow(controls)*nrow(mutants)==0L) return(NULL)
    fit <- retained_odds(sum(mutants$core),sum(mutants$flank_B),
                         sum(controls$core),sum(controls$flank_B))
    data.frame(group=group,n_ctrl=nrow(controls),n_mut=nrow(mutants),
      pooled_mut_retB=fit[1],lo=fit[2],hi=fit[3],ctrl_core=sum(controls$core),
      ctrl_flankB=sum(controls$flank_B),mut_core=sum(mutants$core),mut_flankB=sum(mutants$flank_B),
      row.names=NULL)
  }))
}
