# 65_histones/06_development/section_65z3_held_controls.R
# Does the matched H2AK119ub difference persist when other adult
# controls define the matching levels?
# Unit    One group and one held-out triplet of matched adult pairs.
# Inputs  65y3 counts and 65y sample metadata. Separate from 65z weights.
# Outputs 65_histones/06_development/tables/{held,held_pairs}.tsv,
#         held_weights.rds, validation_profiles.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65z3_held_controls.R

source("65_histones/06_development/fixed_contrasts.R")
source("shared/precision.R")
out <- "65_histones/06_development/tables"
all <- read.delim(file.path(out,"counts.tsv.gz"))
samples <- sample_order(read.delim(file.path(out,"libraries.tsv")),"lab_six")
ctrl <- which(samples$condition=="control")
mut <- which(samples$condition=="mutant")
days <- samples$collection_date[ctrl]
stopifnot(identical(samples$pair[ctrl],1:6),length(unique(days))==4L)
data.table::setDTthreads(1L)
# The younger P50 and P55 collections and older P60 and P68
# collections each supply three matched pairs.
training_sets <- list(younger=c(1L,3L,4L),older=c(2L,5L,6L))
print(samples[c("sample","pair","age","collection_date")])

# 1. Construct weights through group totals within each stratum.
# This independent calculation starts with nm/(n+m) before dividing
# by each side's support. Keep the difference column for direct use.
decile <- function(x) cut(x,breaks=quantile(x,seq(0,1,.1)),include.lowest=TRUE,labels=FALSE)
standardize <- function(g,h) {
  a <- tabulate(h[g$group],max(h))
  b <- tabulate(h[g$others],max(h))
  mass <- a*b/pmax(1,a+b)
  distribute <- function(rows,n) {
    w <- mass[h]*rows/pmax(1,n[h])
    w/sum(w)
  }
  first <- distribute(g$group,a)
  second <- distribute(g$others,b)
  stopifnot(max(abs(rowsum(first-second,h)))<1e-10)
  cbind(group=first,others=second,difference=first-second)
}

# 2. Recover the full and summit sample summaries from this second
# implementation of the four main matching definitions. Check these
# against 65z2 separately, never as input to the weights.
independent <- function(d,region,key) {
  cpm <- relative_counts(d,samples)
  g <- group_masks(d,key)
  size <- decile(log2(d$width))
  late <- decile(d$Conc_late-log2(d$width))
  blocks <- list(none=rep(1L,nrow(d)),marks=as.integer(factor(d$state)),
     signal_width=as.integer(interaction(late,size)),joint=as.integer(interaction(d$state,late,size)))
  rows <- list()
  for (method in names(blocks)) {
    w <- standardize(g,blocks[[method]])
    for (metric in c("mean_logCPM","log_mean_CPM")) {
      signal <- if (metric=="mean_logCPM") crossprod(w[,1:2],log2(cpm+.25)) else
                                         log2(crossprod(w[,1:2],cpm))
      change <- signal[,mut]-signal[,ctrl]
      change <- rbind(change,difference=change[1,]-change[2,])
      means <- t(rowsum(t(change),days)/as.numeric(table(days)))
      rows[[paste(method,metric)]] <- data.frame(region,contrast=key,standardize=method,metric,
        arm=rownames(change),effect=rowMeans(change),date_mean=rowMeans(means),row.names=NULL)
    }
  }
  do.call(rbind,rows)
}
comparisons <- c("up","dn","up_vs_dn")
checks <- list()
for (region in c("full","summit")) {
  d <- all[all$region==region,]
  for (key in comparisons) checks[[paste(region,key)]] <- independent(d,region,key)
}
write_precise(do.call(rbind,checks),file.path(out,"validation_profiles.tsv"))

# 3. Form a new matching level from the training controls. Use the
# mean CPM across the three controls before taking log2 and dividing
# by the original peak width on the log scale. The cases and controls
# used to measure the contrast come from the remaining two dates.
d <- subset(all,region=="full")
cpm <- relative_counts(d,samples)
values <- log2(cpm+.25)
width <- log2(d$width)
late <- d$Conc_late-width
held_fit <- function(key,training) {
  train <- training_sets[[training]]
  test <- setdiff(1:6,train)
  stopifnot(!length(intersect(days[train],days[test])))
  learned <- log2(rowMeans(cpm[,ctrl[train]])+.25)-width
  a <- decile(width)
  b <- decile(late)
  h <- decile(learned)
  blocks <- list(development=interaction(a,d$state,b),
     held_control=interaction(a,d$state,h),both=interaction(a,d$state,b,h),no_balance=rep(1L,nrow(d)))
  g <- group_masks(d,key)
  estimates <- pairs <- saved <- list()
  for (adjust in names(blocks)) {
    stratum <- as.integer(blocks[[adjust]])
    w <- standardize(g,stratum)
    profile <- crossprod(w,values)
    differences <- profile[,mut[test]]-profile[,ctrl[test]]
    estimates[[adjust]] <- data.frame(contrast=key,adjust,train=training,arm=colnames(w),
       train_size=sum(w[,1]>0),ref_size=sum(w[,2]>0),ess=1/sum(w[,1]^2),ref_ess=1/sum(w[,2]^2),
       external=as.numeric(crossprod(w,late)),trained=as.numeric(crossprod(w,learned)),
       held_ctrl=rowMeans(profile[,ctrl[test]]),held_mut=rowMeans(profile[,mut[test]]),
       effect=rowMeans(differences),minimum=apply(differences,1,min),maximum=apply(differences,1,max),
       row.names=NULL)
    pairs[[adjust]] <- data.frame(contrast=key,adjust,train=training,pair=test,date=days[test],
                  control=samples$sample[ctrl[test]],mutant=samples$sample[mut[test]],t(differences),row.names=NULL)
    saved[[adjust]] <- list(dev_id=d$dev_id,stratum=stratum,weights=w,train=train,test=test)
  }
  list(estimated=do.call(rbind,estimates),per_pair=do.call(rbind,pairs),weights=saved)
}

# 4. The two training sets need not give the same retained population.
# Inspect both the tested contrasts and the held control imbalance.
loss <- held_fit("dn","younger")
print(subset(loss$estimated,arm=="difference",c(adjust,external,trained,held_ctrl,effect)))
results <- list()
for (key in comparisons) for (training in names(training_sets))
  results[[paste(key,training)]] <- held_fit(key,training)
estimates <- do.call(rbind,lapply(results,"[[","estimated"))
print(subset(estimates,arm=="difference",c(contrast,train,adjust,train_size,ref_size,effect)))
write_precise(estimates,file.path(out,"held.tsv"))
write_precise(do.call(rbind,lapply(results,"[[","per_pair")),file.path(out,"held_pairs.tsv"))
saveRDS(lapply(results,"[[","weights"),file.path(out,"held_weights.rds"))
cat("Saved held-out comparisons and matching records in",out,"\n")
