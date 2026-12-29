# 87_activity_history/section_87t12_fraction_lost.R
# Does a similar fraction of the normal separation disappear at both ages?
# Unit: one estimator of the late-to-early log2 ratio in a whole library.
# Inputs: 87t07 ratios, 87t10 background contrasts and 87t04 library dates.
# Outputs: tables/compression.tsv, compression_full.tsv, compression_draws.rds,
#          compression_hashes.tsv and compression_precision.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t12_fraction_lost.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/resample_history.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
values <- read.delim(file.path(history_tables,"library_values.tsv"))
background <- read.delim(file.path(history_tables,"background_library_values.tsv"))
B <- 20000L
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(7L)

# 1. With a negative normal log ratio at P12 and a positive one in
# adults, a move toward zero has opposite signs. Express the move as
# a fraction of normal separation. The denominator is the *mean log
# ratio* in controls, not the mean fragment count.
measurements <- values %>% filter(filter=="unique",analysis=="frank_late_early")
series <- setNames(lapply(unique(measurements$estimator),function(est) {
  z <- filter(measurements,estimator==est)
  stopifnot(identical(z$sample,samples$sample))
  z$value
}),unique(measurements$estimator))
stopifnot(identical(background$sample,samples$sample))
series$RoM_bgsub_far_flank <- background$RoM_bgsub
series$RoM_local_enrichment <- background$RoM_local_enrichment
cells <- library_cells(samples,"A")
print(vapply(cells,function(i) mean(series$RoM[i]),0))

# 2. Use the same whole-library draws for the six-significant-digit
# historical reload and the unrounded sensitivity. Keep P12 minus
# adult for the fractional difference and adult minus P12 for the
# interaction in log units.
fraction_lost <- function(x,index) {
  means <- vapply(cells,function(i) mean(x[i]),0,USE.NAMES=FALSE)
  ctrl <- means[c(1,3)]
  effect <- means[c(2,4)]-ctrl
  fraction <- -effect/ctrl
  stopifnot(ctrl[1]<0,ctrl[2]>0)
  y <- matrix(x[index],nrow=nrow(index))
  group <- rep(seq_along(cells),lengths(cells))
  simulated <- sapply(seq_along(cells),function(i) colMeans(y[group==i,,drop=FALSE]))
  draws <- cbind(P12=1-simulated[,2]/simulated[,1],adult=1-simulated[,4]/simulated[,3])
  interval <- function(x) unname(quantile(x,c(.025,.975)))
  a <- interval(draws[,1])
  b <- interval(draws[,2])
  d <- interval(draws[,1]-draws[,2])
  spread <- sum(abs(ctrl))
  result <- data.frame(ctrl_P12=ctrl[1],ctrl_adult=ctrl[2],effect_P12=effect[1],effect_adult=effect[2],
     observed_interaction=effect[2]-effect[1],
     kappa_P12=fraction[1],kappa_P12_lo=a[1],kappa_P12_hi=a[2],
     kappa_adult=fraction[2],kappa_adult_lo=b[1],kappa_adult_hi=b[2],
     kappa_diff=fraction[1]-fraction[2],kappa_diff_lo=d[1],kappa_diff_hi=d[2],
     interaction_if_kappa_P12=-fraction[1]*spread,interaction_if_kappa_adult=-fraction[2]*spread,
     interaction_if_common_kappa=-mean(fraction)*spread)
  list(summary=result,draws=draws)
}

# 3. The “common” prediction uses both observed losses. Its proximity
# to the measured interaction is an algebraic consequence, so inspect
# the uncertainty on the difference itself.
historical <- full <- draws <- hashes <- list()
for (name in names(series)) {
  index <- draw_cells(cells,B,rng)
  hashes[[name]] <- choice_hash(index)
  x <- series[[name]]
  old <- fraction_lost(as.numeric(sprintf("%.6g",x)),index)
  now <- fraction_lost(x,index)
  historical[[name]] <- old$summary
  full[[name]] <- now$summary
  draws[[name]] <- old$draws
}
old <- bind_rows(historical,.id="estimator")
current <- bind_rows(full,.id="estimator")
change <- current[-1]-old[-1]
change <- data.frame(estimator=old$estimator,change)
print(current[,c("estimator","kappa_P12","kappa_adult","kappa_diff","kappa_diff_lo","kappa_diff_hi")])
print(max(abs(as.matrix(change[-1]))))
streams <- data.frame(series=paste0(names(hashes),"_compression"),hash=unlist(hashes),n=B)
write_precise(old,file.path(history_tables,"compression.tsv"))
write_precise(current,file.path(history_tables,"compression_full.tsv"))
write_precise(change,file.path(history_tables,"compression_precision.tsv"))
write_precise(streams,file.path(history_tables,"compression_hashes.tsv"))
saveRDS(draws,file.path(history_tables,"compression_draws.rds"))
cat(B,"library draws per estimator in",history_tables,"\n")
