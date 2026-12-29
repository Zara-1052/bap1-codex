# Rscript verification/rna/check_94n10b.R from research/R in mariner_env.
source("verification/rna/scale_checks.R")
archive <- "../investigations/ub_composition/spike/results/expansion"
d <- read_target("per_library_log2.tsv",archive)
r <- read_scale("reference_spread.tsv")
q <- read_scale("reference_dates.tsv")
raw <- list()
for (i in seq_len(nrow(r))) {
  id <- r$group[i]
  z <- if (id=="both") d else d[d$mark==id,]
  f <- z$ecoli_fraction_of_mouse
  model <- lm(log2(f)~factor(z$collection_date))
  e <- summary(model)$r.squared
  daily <- tapply(log2(f),z$collection_date,mean)
  a <- q[q$group==id,]
  raw[[id]] <- part4(paste(id,"date means and relative range"),
      c(a$log_ratio,r$eta_squared[i],r$dates_fold[i],r$individual_fold[i]),
      c(daily[a$collection_date],e,2^diff(range(daily)),max(f)/min(f)),1e-10)
  raw[[paste(id,"keys")]] <- part4(paste(id,"extreme keys"),c(r$minimum[i],r$maximum[i]),
                                      z$library[c(which.min(f),which.max(f))])
}
f <- read_target("fraction_correlations.tsv",archive)
raw$date <- part4("original date variance fraction",r$eta_squared[1],f$date_eta2[f$n==20],1e-10)
rounded <- subset(read_scale("rounding.tsv"),field=="me3_only")
written <- subset(read_scale("94n_secondary_display.tsv",proof),line==143 & field==2)
raw$round <- part4("intermediate and direct rounding",c(rounded$two_steps,rounded$direct),c(written$written,written$direct))
scale_summary(raw,"10b")
