# 29_joint/section_29j01_reference_thresholds.R
# How often does a gain reach the signal seen at historical H3K27me3 peaks?
# Unit    an adult active summit in an individual me3 track, relative to the training-chromosome peak median
# Inputs  29a2 independent reference peaks, 29b1–2 H2AK119ub panel, 29d1 matched sites and 03b individual signals
# Outputs 29_joint/tables/ reference medians and cutoffs, tertiles, matched and broader site classifications
# From research/R in mariner_env run
# Rscript 29_joint/section_29j01_reference_thresholds.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("shared/decimal_input.R")
out <- joint_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
reference <- fread("29_polycomb/tables/legacy/late_reference.tsv.gz")
matched <- readRDS(file.path(prediction_root,"matched_sites.rds"))
all <- landmark_set(use="all")
signals <- as.data.table(read_panel("ub","local"))
tracks <- c(primary_tracks("me3","ctrl"),primary_tracks("me3","mut"))
probabilities <- c(.05,.10,.25,.50)

# 29j01.1  Scale tracks by the same set of normal reference intervals ----
# Carry the actual nine-significant-digit handoff from 29a2. Each
# library has its own median at the 11,393 training reference peaks.
# The quantile for a typical peak is learned on control tracks only.
written <- as.data.frame(lapply(reference[,..tracks],function(x) sprintf("%.9g",x)),check.names=FALSE)
values <- as.matrix(reparse_decimal(written))[!reference$held,]
medians <- data.table(track=tracks,reference_median=apply(values,2L,median))
stopifnot(all(medians$reference_median>0))
normal <- rowMeans(sweep(values[,1:4],2L,medians$reference_median[1:4],"/"))
double <- reference[held==FALSE,also_P60 & !active_reference]
threshold <- function(signal) {
  data.table(n=length(signal),quantile=probabilities,threshold=quantile(signal,probabilities,names=FALSE))
}
benchmarks <- rbindlist(list(reference=threshold(normal),double_reference=threshold(normal[double])),idcol="group")
cutoff <- benchmarks[group=="reference" & quantile==.10,threshold]
print(medians)
print(benchmarks)
write_precise(medians,file.path(out,"joint_medians.tsv"))
write_precise(benchmarks,file.path(out,"joint_references.tsv"))

# 29j01.2  Learn the joint rule once, before examining reserved chromosomes ----
# The earlier exploratory results suggested high P12 H3K27me3 gain
# together with low adult H3K36me2 change. The five withheld chromosomes
# inherit both tertile limits. Their own ranks cannot move the cutoffs.
train <- matched[held==FALSE]
bounds <- c(1/3,2/3)
# The original dataframe quantile calls a percentile routine. Passing
# 100*q and dividing by 100 inside that routine moves an exactly
# integral rank just below an observed value at ub_2815. Retain
# subtraction from the upper order statistic near the upper endpoint.
thresholds <- function(x) {
  if (direct_probs) return(quantile(x,bounds,names=FALSE))
  position <- (length(x)-1L)*((bounds*100)/100)
  lower <- floor(position)
  p <- position-lower
  values <- sort(x)
  a <- values[lower+1L]
  b <- values[ceiling(position)+1L]
  distance <- float32(b-a)
  ifelse(p>=.5,b-(1-p)*distance,a+p*distance)
}
cuts <- data.table(prob=bounds,e_me3_d=thresholds(train$e_me3_d),k36me2_d=thresholds(train$k36me2_d))
print(cuts)
write_precise(cuts,file.path(out,"joint_thresholds.tsv"))
cuts <- as.data.table(tsv_decimal(file.path(out,"joint_thresholds.tsv")))
classified <- classify_sites(public_reference(matched,signals,medians,cutoff),cuts)
print(classified[,.(sites=.N,new=sum(relative_new),above_tenth=sum(cross)),by=.(early,k36)][order(early,k36)])
print(classified[early==3L & k36==1L,.(sites=.N,new=sum(relative_new)),by=held])
saveRDS(classified,file.path(out,"matched_relative.rds"))

# 29j01.3  Keep a broader denominator for ascertainment checks ----
# A historical interval may already carry H3K27me3, fail the CpG
# requirement, or lack a flanking measurement. Such sites remain
# available here when the next comparison explicitly includes them.
broad <- classify_sites(public_reference(all,signals,medians,cutoff),cuts)
stopifnot(all(classified$landmark %in% broad$landmark))
print(broad[,.(sites=.N,control=sum(epi_me3),new=sum(relative_new)),by=direction])
saveRDS(broad,file.path(out,"broad_relative.rds"))
cat("Saved",nrow(classified),"matched and",nrow(broad),"broader site records under",out,"\n")
