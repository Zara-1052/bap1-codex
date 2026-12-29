# 29_timing/section_29h06_signal_scales.R
# Does the interaction survive changes that preserve only the order of the signals?
# Unit    a pair of independently weighted sites, or the difference in each library relative to external peaks
# Inputs  29h02 weights, 29h03 plots, 29h05 benchmarks and 29c11 raw fragments
# Outputs 29_timing/tables/ within-library probability, mean rank and amplitude statistics, reference spans and age estimates
# From research/R in mariner_env run
# Rscript 29_timing/section_29h06_signal_scales.R

library(data.table)
setDTthreads(1L)
source("29_timing/age_effects.R")
out <- timing_root
d <- timing_cohort()
programs <- timing_weights(d)
reference <- as.data.table(tsv_decimal(file.path(out,"timing_reference_plot.tsv.gz")))
locations <- rbind(d[,.(landmark,chrom,center)],reference[,.(landmark,chrom,center)])
stopifnot(!anyDuplicated(locations$landmark))
counts <- list(P12=fragment_panel("early",locations),adult=fragment_panel("adult",locations))
plots <- readRDS(file.path(out,"signals/plot.rds"))
applications <- list(plot="plot",raw=c("map30","unique","mono","short","long","all","overlap"))

# 29h06.1  Compare the probability that a high-group site has more signal ----
# With independent weighted draws give half credit to a tie. Sort the
# signal once and sum all lower-arm mass strictly below each value plus
# half the mass at that value. The null comparison has probability 0.5.
superiority <- function(values,high,low) {
  index <- order(values,method="radix")
  group <- cumsum(c(TRUE,diff(values[index])!=0))
  mass <- rowsum(cbind(high[index],low[index]),group,reorder=FALSE)
  sum(mass[,1L]*(cumsum(mass[,2L])-.5*mass[,2L]))
}

# Check the sorted calculation on one measured vector, a vector
# with ties and an all-tied vector using the original draw generator.
test_probability <- function(first) {
  rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(13059L)
  examples <- list(measured=first[1:65],tied=array_from_file(rng$integers(0L,20L,65L)),same=rep(1,65L))
  rbindlist(lapply(examples,function(k) {
    weights <- array_from_file(rng$dirichlet(rep(1,65L),size=2L))
    h <- weights[1,]
    l <- weights[2,]
    greater <- outer(k,k,">")+.5*outer(k,k,"==")
    exact <- as.numeric(h %*% greater %*% l)
    v <- c(superiority(k,h,l),superiority(5*k+13,h,l),1-superiority(k,l,h))
    stopifnot(max(abs(v-exact))<1e-8)
    data.table(exact,sorted=v[1],rescaled=v[2],reversed=v[3])
  }),idcol="test")
}

# 29h06.2  Measure the separation of the independent reference groups ----
# The smaller persistent set requires P60 corroboration. For raw
# signals use a per-library CPM multiplier on both targets and
# controls. Plotted references use the nine-digit 29h05 handoff.
age_measurement <- function(method,age) {
  if (method=="plot") {
    obs <- plots$signal[[age]]$local
    control <- as.matrix(reference[,colnames(obs),with=FALSE])
  } else {
    panel <- counts[[age]]
    raw <- panel$counts[[paste0(method,"_local")]]
    normalized <- sweep(raw,2L,1e6/panel$depth[[method]],"*")
    obs <- normalized[seq_len(nrow(d)),]
    control <- normalized[nrow(d)+seq_len(nrow(reference)),]
  }
  high <- reference$group=="positive"
  persistent <- reference$persistent
  median_high <- apply(control[high,],2L,median)
  median_low <- apply(control[!high,],2L,median)
  narrowed <- apply(control[high & persistent,],2L,median)-apply(control[!high & persistent,],2L,median)
  denominator <- median_high-median_low
  stopifnot(all(denominator>0),all(narrowed>0),all(is.finite(obs)))
  ranges <- data.table(mode=method,age=age,sample=colnames(obs),high=median_high,low=median_low,
         difference=denominator,narrower=narrowed,high_n=sum(high),low_n=sum(!high))
  # The original rank routine returns single precision for the
  # plotted float32 track panel. Raw counts divided by library
  # depths instead produce a double-precision rank fraction.
  ranks <- (apply(obs,2L,rank)-.5)/nrow(obs)
  if (method=="plot") ranks <- float32(ranks)
  list(signal=obs,ranks=ranks,controls=ranges)
}

# 29h06.3  Compare ranks and relative differences with the original ratio ----
# Weighted probability compares two arms directly. Mean rank uses
# all 5,037 observations in that library as its common reference.
library_scales <- function(panel,w) {
  h <- w$weights[,1]
  l <- w$weights[,2]
  x <- panel$signal
  control <- panel$controls
  high <- as.vector(crossprod(h,x))
  low <- as.vector(crossprod(l,x))
  probability <- apply(x,2L,superiority,high=h,low=l)
  data.table(mode=control$mode,population=w$population,rule=w$rule,age=control$age,sample=colnames(x),
      rep=rep(1:4,2L),condition=rep(c("ctrl","mut"),each=4L),upper=high,lower=low,
      ratio=log2(high/low),probability=probability-.5,mean_rank=as.vector(crossprod(h-l,panel$ranks)),
      difference=high-low,median=(high-low)/control$high,span=(high-low)/control$difference,
      persistent=(high-low)/control$narrower)
}
statistics <- c("ratio","probability","mean_rank","difference","median","span","persistent")
for (application in names(applications)) {
  signals <- ranges <- tests <- examples <- list()
  for (method in applications[[application]]) {
    values <- setNames(lapply(age_labels,function(age)age_measurement(method,age)),age_labels)
    examples[[method]] <- test_probability(values$P12$signal[,1])
    ranges[[method]] <- rbindlist(lapply(values,"[[","controls"))
    for (w in programs) {
      measures <- lapply(values,library_scales,w=w)
      signals[[length(signals)+1L]] <- rbindlist(measures)
      for (field in statistics) {
        early <- measures$P12[[field]][use_samples("P12",w$rule)]
        adult <- measures$adult[[field]]
        id <- data.table(mode=method,population=w$population,rule=w$rule,statistic=field)
        tests[[length(tests)+1L]] <- cbind(id,age_effect(early,adult))
      }
    }
  }
  results <- rbindlist(tests)
  prefix <- file.path(out,paste0("timing_",application,"_"))
  previous <- fread(paste0(prefix,"effects.tsv.gz"))[region=="local" & summary=="ratio"]
  same <- merge(results[statistic=="ratio"],previous,by=c("mode","population","rule"))
  stopifnot(nrow(same)==nrow(previous),max(abs(same$interaction.x-same$interaction.y))<1e-6)
  print(results[rule=="base" & population=="primary" & mode %in% c("plot","map30"),
             .(mode,statistic,early,adult,interaction,low,high)])
  write_precise(rbindlist(examples,idcol="mode"),paste0(prefix,"rank_checks.tsv"))
  write_precise(results,paste0(prefix,"scales.tsv"))
  write_precise(rbindlist(ranges),paste0(prefix,"ranges.tsv"))
  write_precise(rbindlist(signals),paste0(prefix,"scaled_libraries.tsv.gz"))
}
cat("Saved the seven scales, benchmark ranges and full library values under",out,"\n")
