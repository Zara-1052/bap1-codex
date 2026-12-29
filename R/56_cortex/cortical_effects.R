# 56_cortex/cortical_effects.R
# Average on the same sites before computing a genotype contrast.
# No interaction can be estimated when the outcome is P39 alone.
source("56_cortex/cortical_sums.R")
cortex_columns <- c("tissue","group","rule","mode","metric","contrast")
read_cortex_table <- function(name) data.table::fread(file.path(cortex_tables,paste0("cortical_",name,".tsv.gz")),
                     data.table=FALSE,na.strings="NA",nThread=1L)
age_by_knockout <- function(amount) {
  if (ncol(amount)==2L) return(cbind(P39_control=amount[,1],P39_mutant=amount[,2],
                                 late_effect=amount[,2]-amount[,1]))
  stopifnot(ncol(amount)==4L)
  colnames(amount) <- cortex_outcomes[1:4]
  early <- amount[,2]-amount[,1]
  late <- amount[,4]-amount[,3]
  control <- amount[,3]-amount[,1]
  mutant <- amount[,4]-amount[,2]
  stopifnot(max(abs(late-early-mutant+control))<1e-8)
  cbind(amount,early_effect=early,late_effect=late,control_age=control,mutant_age=mutant,interaction=late-early)
}
# Each array slice contains the joint moment matrix for a chromosome.
# Exclude padded response columns for the P39-only rule.
fit_cortical <- function(gram,n) {
  stopifnot(dim(gram)[3]==19L)
  total <- apply(gram,c(1,2),sum)
  fit <- function(omit) {
    z <- if (omit==0L) total else total-gram[,,omit]
    xx <- z[1:7,1:7]
    if (kappa(xx,exact=TRUE)>=1e4) stop("Singular score design after omitting ",omit)
    solve(xx,z[1:7,7+seq_len(n)])
  }
  beta <- vapply(0:19,fit,matrix(0,7,n))
  setNames(lapply(1:7,function(j) t(beta[j,,])),cortex_terms)
}
# high and low are percentages, positive and negative are expected
# discordance in percentage points. Compute log odds after pooling.
oriented_effects <- function(data,n) {
  mass <- as.numeric(jack_totals(matrix(data$n,ncol=1)))
  if (min(mass)<50L) {print(data[c("chrom","n")]);stop("Fewer than 50 after omission")}
  method <- unique(data$mode)
  fields <- if (method=="all") "mean" else c("high","low","gap","positive","negative")
  terms <- setNames(lapply(fields,function(key) {
    values <- data[paste0(key,seq_len(n)-1L)]
    jack_totals(values)/mass
  }),fields)
  if (method!="all") {
    stopifnot(max(abs(terms$high-terms$low-terms$gap))<1e-7,
              max(abs(terms$positive-terms$negative-terms$gap))<1e-7)
    if (min(terms$positive,terms$negative)>0) terms$log2_odds <- log2(terms$positive/terms$negative)
  }
  terms
}
estimate_cortex <- function(data,gram) {
  stopifnot(identical(data$chrom,autosomes))
  method <- data$mode[1]
  n <- if (data$rule[1]=="P39only") 2L else 4L
  if (method=="fit") {
    result <- fit_cortical(gram[,,data$index+1L],n)
    sites <- sum(data$sites)
  } else {
    result <- oriented_effects(data,n)
    sites <- sum(data$n)
  }
  labels <- data[1,cortical_key]
  labels$sites <- sites
  labels$covered_windows_before_orientation <- sum(data$covered_windows)
  dplyr::bind_rows(lapply(names(result),function(term) {
    contrasts <- age_by_knockout(result[[term]])
    colnames_out <- c("value",paste0("drop",1:19))
    values <- t(contrasts)
    colnames(values) <- colnames_out
    data.frame(labels[rep(1,nrow(values)),],metric=term,contrast=rownames(values),values,row.names=NULL)
  }))
}
# Combine the same omitted chromosome over the four screens. The
# full estimates' min and max are an additional design sensitivity.
summarize_cortex <- function(data) {
  d <- data[order(data$split),]
  stopifnot(identical(as.character(d$split),age_screens))
  averaged <- colMeans(d[c("value",paste0("drop",1:19))])
  se <- sqrt(18/19*sum((averaged[-1]-mean(averaged[-1]))^2))
  half <- qt(.975,18)*se
  data.frame(d[1,cortex_columns],value=averaged[1],lo=averaged[1]-half,hi=averaged[1]+half,
         split_min=min(d$value),split_max=max(d$value),row.names=NULL)
}
