# Rscript verification/external/check_46lm.R
# The archived cross tables have 9 significant digits. Count and group
# decisions must be exact. Allow 2e-10 points absolute for t and jackknife
# limits in small subsets and 5.01e-9 relative for the printed summaries.
source("verification/core/compare.R")
source("shared/age_effects.R")
source("shared/intervals.R")
data.table::setDTthreads(2L)
ref <- "../investigations/ring_dna"
tables <- "46_ring_dna/tables"
history <- "46_ring_dna/historical"
pools <- dna_pools()
ev <- list()
key <- c("panel","direction","within","stratum","support","region")
for (name in c("lab","frequency","gu")) {
  current <- paste0("cross_",name,".tsv.gz")
  prior <- paste0("incorrect_run_",name,".tsv.gz")
  x <- read_tsv(file.path(tables,current))
  y <- read_tsv(file.path(ref,"results",current))
  initial <- read_tsv(file.path(ref,"earlier",prior))
  keys <- c(key,switch(name,lab="mark",frequency="measure",gu=NULL))
  decimal <- switch(name,lab=names(y)[11:ncol(y)],frequency=c("mean","median","chr_lo","chr_hi","q10","q90"),
                    gu=names(y)[10:ncol(y)])
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  ev[[name]] <- compare_tables(x,y,name,keys,decimal,2e-10,5.01e-9)
  if (name=="lab") {
    lab <- y
    old <- initial
    wrong <- read_tsv(file.path(history,prior))
    ev$first <- compare_tables(wrong,initial,"invalid_first_fit",keys,decimal,2e-10,5.01e-9)
    stopifnot(identical(old[pools$sample_id],lab[pools$sample_id]))
  } else {
    stopifnot(identical(initial,y))
    if (name=="frequency") freq <- y
  }
}
# Independent QR refit on the printed input means, separate from the
# R normal equations. Reproduce the original audit's worst discrepancy.
estimates <- list()
for (age in c("P12","adult")) {
  samples <- pools[pools$stage==age, ]
  X <- if (age=="P12") model.matrix(~condition+sex,samples) else model.matrix(~condition+sex+factor(batch),samples)
  response <- t(as.matrix(lab[samples$sample_id]))
  fit <- lm.fit(X,response)
  df <- nrow(X)-fit$rank
  estimate <- fit$coefficients[2, ]
  se <- sqrt(colSums(fit$residuals^2)*chol2inv(qr.R(fit$qr))[2,2]/df)
  estimates[[age]] <- data.frame(estimate,se,df)
}
a <- estimates$P12
b <- estimates$adult
se <- sqrt(a$se^2+b$se^2)
estimates$age_interaction <- data.frame(estimate=b$estimate-a$estimate,se,
            df=se^4/(a$se^4/a$df+b$se^4/b$df))
audit <- list()
for (name in names(estimates)) {
  fit <- estimates[[name]]
  half <- qt(.975,fit$df)*fit$se
  fields <- cbind(fit$estimate,fit$se,fit$estimate-half,fit$estimate+half)
  for (j in 1:4) {
    column <- paste0(name,c("","_se","_lo","_hi")[j])
    before <- abs(old[[column]]-fields[,j])
    after <- abs(lab[[column]]-fields[,j])
    audit[[column]] <- data.frame(column,n=length(after),original_max_error=max(before),
             original_errors_over_1e_minus5=sum(before>1e-5),max_after=max(after))
  }
}
# linpack QR and statsmodels' SVD use distinct t quantile implementations.
ev$ols <- compare_tables(do.call(rbind,audit),file.path(ref,"results/verified_ols.tsv"),"OLS",
                         numeric_fields=c("original_max_error","max_after"),atol=2e-9)
adult <- freq[startsWith(freq$measure,"adult_"), ]
adult$mark <- sub("adult_","",adult$measure)
agreement <- merge(lab,adult,by=c(key,"n","mark"))
stopifnot(nrow(agreement)==nrow(lab),max(abs(agreement$adult-agreement$mean))<2e-6)
# Recheck the two-peak assignments using original full-width intervals.
first <- read_tsv(file.path(tables,"peak_estimates.tsv.gz"))
ub <- subset(first,panel=="ub" & direction=="gain")
ring <- read_tsv("../results/core/ring.tsv.gz")
peaks <- read_tsv("../results/core/ub.tsv.gz")
stopifnot(all(peaks$direction[ub$row+1L]=="gain"),nrow(ub)==15567L)
base <- data.frame(chrom=ub$chrom,start=ub$center,end=ub$center+1L)
for (state in c("gain","loss","other")) {
  hit <- overlaps_bed(base,ring[ring$direction==state & ring$clean, ])
  stopifnot(identical(hit,ub$ring_direction==state))
}
ub$both_down <- ub$total_b1 < -5 & ub$total_b2 < -5
print(aggregate(cbind(total_adult,both_down)~ring_direction+ac_direction,ub,mean))
print(aggregate(both_down~ring_direction+ac_direction,ub,sum))
save_comparison(do.call(rbind,ev),"verification/external/46lm.tsv")
