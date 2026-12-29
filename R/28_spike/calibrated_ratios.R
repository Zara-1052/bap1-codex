# 28_spike/calibrated_ratios.R
# Make the unit of each comparison explicit. A within-date model
# weights dates according to their genotype composition. A mean of
# date differences instead gives one vote to each observed collection.

date_differences <- function(data) {
  d <- data[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
           ctrl_mean=mean(log2_mouse_over_ecoli[genotype=="ctrl"]),
           mut_mean=mean(log2_mouse_over_ecoli[genotype=="mut"])),by=.(mark,collection_date)]
  if (any(d$n_ctrl==0 | d$n_mut==0)) {
    print(d[n_ctrl==0 | n_mut==0])
    stop("Missing genotype in date comparison")
  }
  d[,diff_log2_mut_minus_ctrl:=mut_mean-ctrl_mean]
  d[,ratio:=2^diff_log2_mut_minus_ctrl]
  d[order(mark,collection_date)]
}

# Pairing by suffix was a post hoc assumption. Require a single
# control and mutant on a common date. Carry both sexes for review.
suffix_pairs <- function(data) {
  keep <- c("mark","suffix","collection_date","library","sex","log2_mouse_over_ecoli","count_se_log2")
  base <- data[genotype=="ctrl",..keep]
  test <- data[genotype=="mut",..keep]
  keys <- c("mark","suffix","collection_date")
  if(anyDuplicated(base,by=keys) || anyDuplicated(test,by=keys)) stop("Ambiguous suffix pairing")
  paired <- merge(base,test,by=keys,all=TRUE,suffixes=c("_ctrl","_mut"))
  if(anyNA(paired$library_ctrl) || anyNA(paired$library_mut)) {
    print(paired[is.na(library_ctrl) | is.na(library_mut)])
    stop("Missing suffix partner")
  }
  d <- paired[,.(mark,pair=suffix,collection_date,ctrl=library_ctrl,mut=library_mut,sex_ctrl,sex_mut,
     diff_log2_mut_minus_ctrl=log2_mouse_over_ecoli_mut-log2_mouse_over_ecoli_ctrl,
     count_se=sqrt(count_se_log2_ctrl^2+count_se_log2_mut^2))]
  d[,ratio:=2^diff_log2_mut_minus_ctrl]
  d
}

# A simple t interval across units, stored on both the log and
# original ratio scales. Sensitivity analyses use the same statistic.
mean_ratio <- function(delta) {
  n <- length(delta)
  stopifnot(n>=2L,all(is.finite(delta)))
  center <- mean(delta)
  se <- sd(delta)/sqrt(n)
  h <- qt(.975,n-1L)*se
  data.table(n,mean=center,sd=sd(delta),lo=center-h,hi=center+h,ratio=2^center,
       ratio_lo=2^(center-h),ratio_hi=2^(center+h),p=2*pt(-abs(center/se),n-1L))
}

# Separate model for each mark. CTRL is the baseline. Return the
# design and library ordering alongside the adjusted coefficient.
date_fit <- function(d) {
  input <- data.frame(library=d$library,log2=d$log2_mouse_over_ecoli,
       date=factor(d$collection_date,levels=sort(unique(d$collection_date))),
       genotype=factor(d$genotype,levels=c("ctrl","mut")))
  fit <- lm(log2~date+genotype,data=input,x=TRUE,y=TRUE)
  stopifnot(fit$rank==ncol(fit$x),fit$df.residual>0L)
  b <- unname(coef(fit)["genotypemut"])
  se <- sqrt(vcov(fit)["genotypemut","genotypemut"])
  df <- fit$df.residual
  h <- qt(.975,df)*se
  row <- data.table(mark=unique(d$mark),model="log2 ~ date + genotype (OLS)",
       genotype_log2=b,se,df,lo=b-h,hi=b+h,ratio=2^b,ratio_lo=2^(b-h),ratio_hi=2^(b+h),
       p=2*pt(-abs(b/se),df),resid_sd=sqrt(sum(resid(fit)^2)/df))
  list(results=row,inputs=input,design=fit$x,coefficients=coef(fit),fitted=fitted(fit),residuals=resid(fit))
}
