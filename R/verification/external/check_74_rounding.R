# Rscript verification/external/check_74_rounding.R
# Recount only the three sets of positions where four output fields
# crossed zero at <4e-15 points. Keep integer numerators at a common
# denominator through each chromosome sum and every resampled sum.
source("verification/core/compare.R")
source("74_tet_reads/position_sums.R")
source("74_tet_reads/paired_contrasts.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
path <- "verification/external"
cases <- read_tsv(file.path(path,"74cd_near_zero.tsv"))
draws <- rbind(observed=rep(1,19),pc_draws())
stopifnot(nrow(cases)==4L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

extract_cases <- function(chr) {
  positions <- direct_sets(chr)
  n <- length(pc_support(chr)$pos)
  records <- list()
  for (mode in unique(cases$mode)) {
    x <- channel_counts(chr,mode,n)
    for (i in which(cases$mode==mode)) {
      tag <- cases[i, ]
      dyads <- positions[[paste(tag$group,tag$window)]]$index
      if (is.null(dyads)) next
      if (tag$support=="dyad4_wt2") {
        totals <- dyad_counts(x)
        ix <- dyads[shared_channels(totals$n[dyads,c(1:2,5:6),drop=FALSE])]
        cols <- c(1:2,5:6)
      } else {
        totals <- x
        strand <- strand_rows(dyads)
        ix <- strand[shared_channels(totals$n[strand, ,drop=FALSE])]
        cols <- 1:6
      }
      if (!length(ix)) next
      count <- totals$n[ix,cols,drop=FALSE]
      call <- totals$C[ix,cols,drop=FALSE]
      if (tag$contrast=="WT2_WT1") {
        numerator <- call[,c(6,4),drop=FALSE]
        denominator <- count[,c(6,4),drop=FALSE]
        multiplier <- c(1,-1)
      } else {
        m <- seq(1,ncol(call),by=2)
        bs <- m+1L
        denominator <- count[,bs]*count[,m]
        signed <- call[,bs]*count[,m]-call[,m]*count[,bs]
        numerator <- if (tag$mark=="projected") pmax(signed,0) else call[,bs]*(count[,m]-call[,m])
        multiplier <- if (tag$contrast=="vs_mean") c(2,-1,-1) else c(1,-1)
      }
      records[[i]] <- data.frame(case=i,chr,index=rep(ix,length(multiplier)),component=rep(seq_along(multiplier),each=length(ix)),
               multiplier=rep(multiplier,each=length(ix)),numerator=as.vector(numerator),denominator=as.vector(denominator))
    }
  }
  dplyr::bind_rows(records)
}
parts <- parallel::mclapply(chromosomes,extract_cases,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(parts,is.data.frame,TRUE)))
data <- dplyr::bind_rows(parts)
write_precise(data,file.path(path,"74_rational_inputs.tsv.gz"))
common_multiple <- function(a,b) {
  x <- a
  y <- b
  while (y>0) {
    rem <- x%%y
    x <- y
    y <- rem
  }
  (a/x)*b
}
exact <- list()
for (i in seq_len(nrow(cases))) {
  t <- data[data$case==i, ]
  scale <- Reduce(common_multiple,as.double(unique(t$denominator)))
  terms <- (scale/t$denominator)*t$numerator*t$multiplier
  stopifnot(all(terms==round(terms)),19*sum(abs(terms))<2^53)
  totals <- numeric(19)
  sums <- rowsum(terms,match(t$chr,chromosomes))
  totals[as.integer(rownames(sums))] <- sums[,1]
  n <- tabulate(match(t$chr[t$component==1L],chromosomes),nbins=19)
  top <- drop(draws %*% totals)
  bottom <- drop(draws %*% n)*scale*max(t$multiplier)
  stopifnot(max(bottom)<2^53)
  value <- 100*top/bottom
  interval <- if (is.finite(cases$lo_ref[i])) quantile(value[-1],c(.025,.975),type=7L) else c(NA,NA)
  exact[[i]] <- data.frame(case=i,stage="integer",value=value[1],lo=interval[1],hi=interval[2],
                           sites=sum(n),unit_denominator=scale)
}
checks <- do.call(rbind,exact)
print(checks)
replay <- file.path(path,"iterations/74")
steps <- read_parquet(file.path(replay,"case_steps.parquet"))
native <- data.frame(case=1:4,stage="R",value=cases$value_new,lo=cases$lo_new,hi=cases$hi_new)
archive <- data.frame(case=1:4,stage="archive",value=cases$value_ref,lo=cases$lo_ref,hi=cases$hi_ref)
steps <- dplyr::bind_rows(steps,native,archive,checks)
write_precise(steps[order(steps$case), ],file.path(path,"74_reduction_steps.tsv"))
stopifnot(checks$lo[1]==0,all(checks$value[2:4]==0))

# Compare full precision outputs of the R accumulation with both
# decimal readings of the archived position sums for affected inputs.
raw <- direct_sums("position")
old <- read_parquet(file.path(replay,"case_inputs.parquet"))
new <- list()
for (i in seq_len(nrow(cases))) {
  tag <- cases[i, ]
  sel <- raw[raw$mode==tag$mode & raw$group==tag$group & raw$window==tag$window & raw$support==tag$support, ]
  for (mark in unique(old$measure[old$case==i])) {
    new[[paste(i,mark)]] <- data.frame(case=i,chrom=sel$chrom,n=sel$n,measure=mark,R=sel[[mark]])
  }
}
full <- dplyr::bind_rows(new)
for (label in c("stored","parsed")) {
  vals <- old[old$stage==label,c("case","chrom","n","measure","total")]
  names(vals)[5] <- label
  full <- dplyr::full_join(full,vals,by=c("case","chrom","n","measure"),relationship="one-to-one")
}
stopifnot(!anyNA(full))
write_precise(full[full$R!=full$stored | full$R!=full$parsed, ],file.path(path,"74_reduction_changes.tsv"))

# For every stratum test the weights and effective count calculation
# before evaluating the corrected and historical integer conversions.
weights <- read_tsv(file.path(direct_tables,"channel_weights.tsv.gz"))
expected <- read_parquet(file.path(replay,"weights.parquet"))
support <- read_tsv(file.path(direct_tables,"effective_support.tsv.gz"))
keys <- c("mode","group","window","match")
weights <- dplyr::inner_join(weights,support[c(keys,"computed")],by=keys,relationship="many-to-one")
fields <- c(paste0(pc_channels,"_weight"),"computed")
a <- compare_tables(weights,expected,"inverse weights",c(keys,"bin"),fields,4e-15,4e-15)
save_comparison(a,file.path(path,"74_weights.tsv"))
