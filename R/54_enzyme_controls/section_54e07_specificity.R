# 54_enzyme_controls/section_54e07_specificity.R
# Can a coefficient on a nuisance predictor identify a second enzyme?
# Unit: an equally weighted octamer with a reverse complement in one purified reaction.
# Inputs: 54e04 DNMT1 scores, 54e06 counts and two-reaction six-mer summary.
# Outputs: tables/pure_specificity.tsv.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e07_specificity.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
source("54_enzyme_controls/hairpin_calls.R")
scores <- read_control("biochemical_scores.tsv.gz")
d1 <- read_control("dnmt1.tsv")
six <- read_control("balanced/dnmt3a.tsv")
paired <- read_control("balanced/profiles.tsv")
profiles <- c("dukatz_r1","dukatz_r2")
fits <- list()

# 1. Compare the original ordinal and log HM maintenance predictors.
# A nonlinear response or another preparation's measurement could
# absorb a slope previously attributed to a correlated predictor.
for (label in profiles) {
  d <- paired[paired$file==label & paired$bases==8 & is.finite(paired$probability),]
  y <- 100*(d$left-d$right)/d$n
  base <- score_matrix(d$word,scores)
  other <- six[[setdiff(profiles,label)]]
  z <- (other-mean(other))/sqrt(mean((other-mean(other))^2))
  core <- substr(d$word,2,7)
  a <- scores$plus_A[match(d$word,scores$plus_word)]
  reverse <- match(d$rc,d$word)
  stopifnot(!anyNA(reverse))
  for (method in c("ordinal","log_HM")) for (nonlinear in c(FALSE,TRUE)) for (auxiliary in c(FALSE,TRUE)) {
    design <- cbind(constant=1,base)
    if (method=="log_HM") design[,"D1"] <- d1$d_log_z_HM[match(core,d1$hexamer)]
    if (nonlinear) design <- cbind(design,A2=a^2-a[reverse]^2,A3=a^3-a[reverse]^3)
    if (auxiliary) design <- cbind(design,other_trial=(z-z[rc])[match(core,six$word)])
    fit <- lm.fit(design,y)
    stopifnot(fit$rank==ncol(design))
    fits[[length(fits)+1L]] <- data.frame(file=label,D1_profile=method,nonlinear,auxiliary,n_words=length(y),
         as.list(fit$coefficients),r2=1-sum(fit$residuals^2)/sum((y-mean(y))^2),condition=kappa(design,exact=TRUE))
  }
}
result <- bind_rows(fits)
print(select(result,file,D1_profile,nonlinear,auxiliary,A,D1,r2,condition))
write_precise(result,file.path(enzyme_tables,"pure_specificity.tsv"))
cat(nrow(result),"purified-reaction fits in",enzyme_tables,"\n")
