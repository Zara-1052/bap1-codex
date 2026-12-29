# 87_activity_precision/section_87e_information_by_band.R
# Is information specific to the DNA band or shared across the peak?
# Unit: one pair of prediction models on the same test observations.
# Inputs: 87c specifications, 87d forecasts and matching row IDs.
# Outputs: 87_activity_precision/tables/{transfer_scores.tsv,
#          transfer_errors.tsv.gz,transfer_precision.tsv}
# Working directory: research/R
# Rscript 87_activity_precision/section_87e_information_by_band.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/peak_predictors.R")
tests <- read.delim(file.path(activity_tables,"transfer_tests.tsv"))
x <- read_activity("transfer")
data.table::setDTthreads(1L)
np <- reticulate::import("numpy",convert=FALSE)
read_prediction <- function(method,target) {
  d <- readRDS(file.path(transfer_fits,paste0(method,"_",target,".rds")))
  stopifnot(identical(d$ref,x$ref),identical(d$chr_n,x$chr_n),all(d$truth==x[[target]]))
  d
}

# 1. Use one DNA batch and the 1–2 kb flanks to compare activity
# information at this band with information at the other two. Positive
# means that retaining the local measurements gives the better forecast.
p <- read_prediction("ridge","batch1_mid")
a <- p$bands_without_activity_same
b <- p$bands_without_activity_others
additional <- (p$truth-a)^2-(p$truth-b)^2
print(head(data.frame(p[c("ref","chr_n","truth")],without_same=a,without_others=b,additional)))
print(rowsum(additional,p$chr_n))

# 2. Preserve the recorded precision. Q² itself uses the two inputs
# as doubles. The loss comparison used the single-precision stored
# outcome for the denominator. Report the effect of this distinction.
score_target <- function(method,target) {
  panel <- read_prediction(method,target)
  planned <- tests[tests$target==target, ]
  y <- panel$truth
  mean32 <- reticulate::py_to_r(np$mean(np$array(y,dtype="float32"))$item())
  by_chr <- function(v) as.numeric(rowsum(v,panel$chr_n)[as.character(1:19),1])
  sst <- by_chr(float32(float32(y-mean32)^2))
  full_sst <- by_chr((y-mean(y))^2)
  scores <- blocks <- sensitivity <- list()
  for (i in seq_len(nrow(planned))) {
    test <- planned[i, ]
    id <- data.frame(method,test[c("target","model","block","position")],row.names=NULL)
    low <- by_chr((y-panel[[test$lower]])^2)
    high <- by_chr((y-panel[[test$upper]])^2)
    gain <- low-high
    before <- 1-sum(low)/sum(full_sst)
    after <- 1-sum(high)/sum(full_sst)
    change <- function(den) {
      delta <- sum(gain)/sum(den)
      omitted <- (sum(gain)-gain)/(sum(den)-den)
      half <- 2.100922*sqrt(18*mean((omitted-mean(omitted))^2))
      data.frame(delta,genome_lo=delta-half,genome_hi=delta+half)
    }
    primary <- change(sst)
    exact <- change(full_sst)
    stopifnot(abs((after-before)-primary$delta)<1e-12+1e-7*abs(primary$delta))
    scores[[i]] <- data.frame(id,before,after,primary,wins=sum(gain>0))
    blocks[[i]] <- data.frame(id,chr_n=1:19,sst,sse_low=low,sse_high=high,row.names=NULL)
    sensitivity[[i]] <- data.frame(id,original=primary$delta,double=exact$delta,
         shift=exact$delta-primary$delta,lo=exact$genome_lo,hi=exact$genome_hi,
         sign_change=sign(exact$delta)!=sign(primary$delta),
         interval_change=(exact$genome_lo>0)!=(primary$genome_lo>0) |
                         (exact$genome_hi<0)!=(primary$genome_hi<0))
  }
  list(scores=bind_rows(scores),chromosomes=bind_rows(blocks),precision=bind_rows(sensitivity))
}

# 3. Whole-peak predictors can overlap the band being tested.
# Interpret same_minus_others only for models with all bands specified.
results <- list()
for (method in c("ridge","tree")) for (target in sort(unique(tests$target)))
    results[[paste(method,target)]] <- score_target(method,target)
scores <- bind_rows(lapply(results,"[[","scores"))
errors <- bind_rows(lapply(results,"[[","chromosomes"))
precision <- bind_rows(lapply(results,"[[","precision"))
stopifnot(nrow(scores)==nrow(tests)*2L,!anyDuplicated(scores[c("method","target","model","block","position")]))
print(filter(scores,model=="bands",position=="same_minus_others") %>%
       select(method,target,block,delta,genome_lo,genome_hi,wins))
print(precision[which.max(abs(precision$shift)), ])
write_precise(scores,file.path(activity_tables,"transfer_scores.tsv"))
write_precise(errors,file.path(activity_tables,"transfer_errors.tsv.gz"))
write_precise(precision,file.path(activity_tables,"transfer_precision.tsv"))
cat(nrow(scores),"comparisons and",nrow(errors),"chromosome losses in",activity_tables,"\n")
