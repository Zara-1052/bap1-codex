# 70_purkinje/share_comparison.R
# Historical section 26 and the same statistics under changed coverage.
# A share measures the composition of typed CG. In these calculations it
# has units of a fraction, and a change is mutant minus its own control.
join_shares <- function(bap1,tet) {
  left <- dplyr::transmute(bap1,gene,chr,start,end,chromatin_state,ratio_ctrl_bap1=ratio_ctrl,
      ratio_mut_bap1=ratio_mut,delta_ratio_bap1=delta_ratio)
  right <- dplyr::transmute(tet,gene,ratio_wt_tet=ratio_wt,ratio_ko_tet=ratio_ko,delta_ratio_tet)
  d <- dplyr::inner_join(left,right,by="gene",relationship="one-to-one")
  keep <- is.finite(d$delta_ratio_bap1) & is.finite(d$delta_ratio_tet)
  d <- d[keep, ]
  d$relative_delta_bap1 <- d$delta_ratio_bap1/pmax(d$ratio_ctrl_bap1,.01)
  d$relative_delta_tet <- d$delta_ratio_tet/pmax(d$ratio_wt_tet,.01)
  d[c("gene","chr","start","end","chromatin_state","ratio_ctrl_bap1","ratio_mut_bap1",
      "delta_ratio_bap1","relative_delta_bap1","ratio_wt_tet","ratio_ko_tet","delta_ratio_tet","relative_delta_tet")]
}

# The earlier reference group for each effect size was an equal-length
# vector of zeros. Its within-group variance is zero. The two-sample
# pooled SD is therefore the observed SD divided by sqrt(2).
effects_against_zero <- function(delta) {
  cliff <- mean(sign(delta))
  cohen <- mean(delta)/sqrt(var(delta)/2)
  data.frame(median=median(delta),percent_down=100*mean(delta<0),cliff,cohen,
     cliff_magnitude=cut(abs(cliff),c(-Inf,.147,.33,.474,Inf),right=FALSE,
                         labels=c("negligible","small","medium","large")),
     cohen_magnitude=cut(abs(cohen),c(-Inf,.2,.5,.8,Inf),right=FALSE,
                         labels=c("negligible","small","medium","large")))
}

# Preserve the old bins as numerical predicates only. A value of
# minus one does not prove that every measured 5hmCG disappeared.
response_bins <- function(d) {
  a <- d$relative_delta_bap1
  b <- d$relative_delta_tet
  c(strong=sum(a< -.5),moderate=sum(a>= -.5 & a< -.1),weak=sum(a>= -.1),
    minus_one=sum(b== -1),zero=sum(abs(b)<1e-10),other=sum(b!= -1 & abs(b)>=1e-10))
}
share_quantiles <- function(a,b) {
  probability <- seq(0,1,length.out=min(length(a),5000L))
  data.frame(probability,bap1_q=quantile(a,probability,names=FALSE),
             tet_q=quantile(b,probability,names=FALSE))
}
rank_test <- function(x,y) {
  fit <- suppressWarnings(cor.test(x,y,method="spearman"))
  c(rho=unname(fit$estimate),p=fit$p.value)
}

# Retain both the rank correlation of residuals and the increment
# in linear-model R-squared. They answer different questions.
baseline_models <- function(d) {
  a <- lm(rank(delta_ratio_bap1)~rank(ratio_ctrl_bap1)+rank(ratio_wt_tet),data=d)
  b <- lm(rank(delta_ratio_tet)~rank(ratio_ctrl_bap1)+rank(ratio_wt_tet),data=d)
  full <- lm(rank(delta_ratio_tet)~rank(delta_ratio_bap1)+rank(ratio_ctrl_bap1)+rank(ratio_wt_tet),data=d)
  r2 <- summary(b)$r.squared
  full_r2 <- summary(full)$r.squared
  residuals <- data.frame(gene=d$gene,lab=residuals(a),tet=residuals(b),full=residuals(full))
  list(residuals=residuals,association=rank_test(residuals$lab,residuals$tet),
       r2=r2,full=full_r2,added=full_r2-r2,baseline_pct=100*r2/full_r2,
       coefficients=list(lab=coef(a),tet=coef(b),full=coef(full)))
}
state_differences <- function(d) {
  states <- split(d,d$chromatin_state)
  results <- lapply(states,function(x) {
    a <- x$delta_ratio_bap1
    b <- x$delta_ratio_tet
    fit <- suppressWarnings(wilcox.test(a,b,paired=TRUE))
    data.frame(chromatin_state=x$chromatin_state[1],n=nrow(x),
       wilcox_p=fit$p.value,bap1_median=median(a),tet_median=median(b))
  })
  tab <- dplyr::bind_rows(results)
  tab$p_adj <- p.adjust(tab$wilcox_p,"BH")
  tab
}
# All comparisons share the same two-arm direction and the rank
# adjustment. Keep QQ points and raw test results with their summary.
compare_shares <- function(d) {
  a <- d$delta_ratio_bap1
  b <- d$delta_ratio_tet
  ar <- d$relative_delta_bap1
  br <- d$relative_delta_tet
  lab <- effects_against_zero(a)
  tet <- effects_against_zero(b)
  abs_qq <- share_quantiles(a,b)
  rel_qq <- share_quantiles(ar,br)
  absolute <- rank_test(a,b)
  relative <- rank_test(ar,br)
  subset <- br!= -1 & abs(br)>1e-10
  partial <- if (sum(subset)>30) rank_test(ar[subset],br[subset]) else c(rho=NA_real_,p=NA_real_)
  fit <- baseline_models(d)
  ks <- ks.test(a,b)
  counts <- response_bins(d)
  stopifnot(sum(counts)==2*nrow(d))
  values <- c(genes=nrow(d),lab_median=median(a),tet_median=median(b),
       ratio_of_medians=median(a)/median(b),lab_relative=median(ar),tet_relative=median(br),
       ratio_of_relative_medians=median(ar)/median(br),lab_cliff=lab$cliff,tet_cliff=tet$cliff,
       lab_pct_down=lab$percent_down,tet_pct_down=tet$percent_down,
       lab_relative_pct_down=100*mean(ar<0),tet_relative_pct_down=100*mean(br<0),
       lab_cohen=lab$cohen,tet_cohen=tet$cohen,ks=unname(ks$statistic),ks_p=ks$p.value,
       rho=absolute[[1]],rho_p=absolute[[2]],relative_rho=relative[[1]],relative_p=relative[[2]],
       qq_slope=unname(coef(lm(bap1_q~0+tet_q,abs_qq))),
       relative_qq_slope=unname(coef(lm(bap1_q~0+tet_q,rel_qq))),
       100*counts[c(4:6,1:3)]/nrow(d),residual_rho=fit$association[[1]],residual_p=fit$association[[2]],
       baseline_r2=fit$r2,full_r2=fit$full,increment=fit$added,baseline_pct=fit$baseline_pct,
       partial_rho=partial[[1]],partial_p=partial[[2]])
  diagnostics <- c(lab_variance=var(ar),tet_variance=var(br),nonconstant=sum(subset),
       rho_fraction=1-fit$association[[1]]/absolute[[1]],constant_pct=100*sum(counts[c(4,5)])/nrow(d))
  list(summary=values,diagnostics=diagnostics,absolute=abs_qq,relative=rel_qq,counts=counts,
       lab=lab,tet=tet,states=state_differences(d),baseline=fit)
}
