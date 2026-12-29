# 62_mixture_critique/section_62e_unseen_state.R
# What fraction of P12 DNA could already have the donor profile required in adults?
# Unit    A held-out window, then one A/B pair of group means per chromosome resample.
# Inputs  45l compact estimates, 62d ranks, chromosome multiplicities and rounded sums.
# Outputs 62_mixture_critique/tables/rank_check.tsv and occupancy.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62e_unseen_state.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/physical_limits.R")
compact <- readRDS("45_acquisition/tables/windows.rds")
compact$chrom <- as.integer(sub("chr","",compact$chrom))
ranks <- read.delim(file.path(out,"ranks.tsv.gz"))
draws <- readRDS(file.path(out,"draws.rds"))
raw <- model_table("chromosome_sums_model.tsv.gz")
raw <- subset(raw,spec=="all" & assay=="evoC" & unit=="mean")

# 1. Rebuild the training and held-out changes independently from the
# opposite columns in the compact file. A is signed toward decreases.
comparisons <- list()
for (code in screens) for (group in c("A","B")) {
  order <- ranks[ranks$screen==code & ranks$arm==group,]
  order <- order[order(order$rank),]
  labels <- if (group=="A") compact$flag_both & !compact$flag_ac_loss else
    compact$flag_ac_loss & !compact$flag_both
  selected <- compact[compact[[paste0("gain",code)]] & labels,]
  key <- function(x) paste(x$chrom,x$start,sep="/")
  stopifnot(!anyDuplicated(key(order)),!anyDuplicated(key(selected)),setequal(key(order),key(selected)))
  d <- selected[match(key(order),key(selected)),]
  sign <- if (group=="A") -1 else 1
  alternate <- paste0(substr(code,1,1),3L-as.integer(substr(code,2,2)))
  training <- d[[paste0("total_adult",alternate)]]
  held <- d[[paste0("total_adult",code)]]
  stopifnot(max(abs(training-order$training_delta))<=1e-5)
  for (fraction in c(100,50,20,10,5)) {
    i <- choose_fraction(seq_len(nrow(order)),fraction)
    if (length(i)<length(training)) stopifnot(min(sign*training[i])>=max(sign*training[-i]))
    y <- sign*held[i]
    responses <- cbind(signed_mean=y,positive=y>0,at_least5=y>=5,opposite5=y<= -5,
                       within5=abs(y)<5,at_least20=y>=20)
    estimates <- chromosome_means(d$chrom[i],responses,draws)$means
    ends <- t(apply(estimates,2,interval))
    comparisons[[length(comparisons)+1L]] <- data.frame(screen=code,arm=group,pct=fraction,
      n=length(i),term=colnames(responses),value=estimates[1,],low=ends[,1],high=ends[,2],
      hits=c(NA_integer_,colSums(responses)[-1L]),row.names=NULL)
  }
}
checks <- do.call(rbind,comparisons)
print(subset(checks,screen=="11" & pct==10))
write_precise(checks,file.path(out,"rank_check.tsv"))

# 2. Suppose a fraction f of the original adult control DNA is replaced
# by one donor. The required percentage is control + change/f. At P12 the
# same donor cannot contribute more modified or unmodified DNA than observed.
occupancy <- function(pair) {
  control <- cbind(pair$A[,"ctrl"],pair$B[,"ctrl"])
  mutant <- cbind(pair$A[,"mut"],pair$B[,"mut"])
  early <- cbind(pair$A[,"early"],pair$B[,"early"])
  stopifnot(min(early)>0,max(early)<100)
  delta <- mutant-control
  bounds <- minimum_replacement(control,delta)
  least <- pmax(bounds[,1],bounds[,2])
  stopifnot(all(least>0 & least<=1))
  limits <- list(minimum_replacement=least)
  for (name in c("minimum","all")) {
    f <- if (name=="minimum") least else rep(1,length(least))
    donor <- control+delta/f
    m <- pmax(donor/early,(100-donor)/(100-early))
    h <- 1/pmax(m[,1],m[,2])
    stopifnot(min(donor)> -1e-6,max(donor)<100+1e-6,max(h)<=1,min(h)>0,
              max(abs(control*(1-f)+donor*f-mutant))<1e-8)
    if (all(h<1)) {
      remainder <- (early-h*donor)/(1-h)
      stopifnot(min(remainder)>= -1e-6,max(remainder)<=100+1e-6)
    }
    limits[[paste0(name,"_P12_max")]] <- h
    limits[[paste0(name,"_enrichment_min")]] <- f/h
    limits[[paste0(name,"_required_A")]] <- donor[,1]
    limits[[paste0(name,"_required_B")]] <- donor[,2]
  }
  stopifnot(all(limits$minimum_enrichment_min<=limits$all_enrichment_min+1e-8))
  limits
}

# 3. Evaluate all assignments separately, then their average. The
# resulting proportions are on a zero-to-one scale, unlike 62d's percents.
results <- list()
for (pct in sort(unique(raw$pct))) {
  cases <- list()
  for (code in screens) {
    arms <- list()
    for (arm in c("A","B")) {
      use <- raw$pct==pct & raw$screen==code & raw$panel==arm
      arms[[arm]] <- aggregate_draws(raw[use,],c("ctrl","mut","early"),draws)
    }
    cases[[code]] <- arms
  }
  average <- function(name) Reduce("+",lapply(cases,"[[",name))/length(cases)
  cases$mean <- list(A=average("A"),B=average("B"))
  for (code in names(cases)) {
    values <- occupancy(cases[[code]])
    ci <- t(vapply(values,interval,numeric(2)))
    results[[length(results)+1L]] <- data.frame(pct=pct,screen=code,term=names(values),
      value=vapply(values,"[",0,1L),low=ci[,1],high=ci[,2],row.names=NULL)
  }
}
limits <- do.call(rbind,results)
print(subset(limits,pct==10 & screen=="mean"))
write_precise(limits,file.path(out,"occupancy.tsv"))
cat("Saved signed held-out counts and source occupancy limits to",out,"\n")
