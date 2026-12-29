# 56_strand_audit/word_regression.R
# Turn additive counts into one fitted comparison, then repeat
# with each of nineteen autosomes removed from both sides together.
source("56_strand_audit/score_designs.R")
kinds <- c("both","both_odds","one","one_odds","single","single_odds","missing")

# The first and second arms are control and mutant for paired-strand
# measurements. At disjoint single-side sites the outcome already is
# mutant minus control. Fit the minus sites first, then the plus sites.
strand_arms <- function(d,kind) {
  single <- startsWith(kind,"single")
  direction <- if (single) c("minus","plus") else c("c","m")
  lapply(direction,function(prefix) {
    if (kind=="missing") return(list(w=d$grid,y=d[[paste0(prefix,"asym")]]))
    name <- if (single) prefix else paste0(prefix,sub("_odds$","",kind))
    if (endsWith(kind,"odds")) {
      positive <- d[[paste0(name,"10")]]
      other <- d[[paste0(name,"01")]]
      return(list(w=positive+other,y=positive))
    }
    list(w=d[[name]],y=d[[paste0(name,"diff")]])
  })
}

# The linear response is a fraction. The logistic comparison uses
# p(1-q) and q(1-p) as fractional discordant counts. Refit the
# intercept and all nuisance slopes even for very low coverage.
fit_strands <- function(w,y,model,motifs,logistic=FALSE) {
  x <- weighted_design(motifs,w,model)
  if (logistic) {
    stopifnot(model!="central")
    beta <- numeric(ncol(x))
    for (step in 1:50) {
      p <- plogis(as.vector(x%*%beta))
      score <- crossprod(x,y-w*p)
      if (max(abs(score))<1e-7) break
      hessian <- crossprod(x*(w*p*(1-p)),x)
      beta <- beta+as.vector(solve(hessian,score))
    }
    if (max(abs(score))>=1e-7) stop("No convergence for ",model," score ",max(abs(score)))
  } else {
    beta <- 100*as.vector(solve(crossprod(x*w,x),crossprod(x,y)))
  }
  names(beta) <- colnames(x)
  beta[definitions[[model]]]
}
# Use each full or omitted sum of weights to design the central
# 6-mer adjustment. Empty word classes stay in the table with no weight.
refit_arm <- function(arm,model,motifs,logistic) {
  w <- jack_totals(arm$w)
  y <- jack_totals(arm$y)
  out <- do.call(rbind,lapply(seq_len(20L),function(i)
        fit_strands(w[i,],y[i,],model,motifs,logistic)))
  rownames(out) <- rownames(w)
  out
}
fit_pair <- function(d,kind,model,motifs) {
  arms <- strand_arms(d,kind)
  first <- refit_arm(arms[[1]],model,motifs,endsWith(kind,"odds"))
  second <- refit_arm(arms[[2]],model,motifs,endsWith(kind,"odds"))
  list(first=first,second=second,change=second-first)
}
genomic_summary <- function(x) {
  stopifnot(length(x)==20L,all(is.finite(x)))
  estimate <- unname(x[1])
  omitted <- x[-1]
  se <- sqrt(18/19*sum((omitted-mean(omitted))^2))
  half <- qt(.975,18)*se
  data.frame(estimate,se,lo=estimate-half,hi=estimate+half,
       omit_min=min(omitted),omit_max=max(omitted))
}
