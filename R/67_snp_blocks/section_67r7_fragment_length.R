# 67_snp_blocks/section_67r7_fragment_length.R
# Do different fragment lengths and quality filters give the same regional map?
# Unit    One supported autosomal megabase per date, then one mean across dates.
# Inputs  67r1 length-stratified counts, 67r4 pooled proxy, 26 quiet-chromatin regional measurements.
# Outputs 67_snp_blocks/redteam/claim3_{length_class_maps.tsv.gz,tail_other_marks.tsv} and supporting comparisons.
# From research/R run   Rscript 67_snp_blocks/section_67r7_fragment_length.R

source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
out <- Sys.getenv("REDTEAM_MAP_FOLDER","67_snp_blocks/redteam")
input <- readRDS(file.path(out,"map_inputs.rds"))
catalog <- subset(input$metadata,mark=="H2AK119ubLate")
prior <- read_review("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz")
ub <- investigator_map(prior,"H2AK119ubLate")
ub <- ub[complete.cases(ub),]
dates <- names(ub)[-(1:2)]
mean_ub <- rowMeans(ub[dates])
position <- match(mb_key(ub),mb_key(input$support))
stopifnot(!anyNA(position))
data.table::setDTthreads(1L)

# 1. Divide each library pool by its own total over every bin in that
# length and quality class. Use the investigator's supported bins to
# evaluate maps. The length counts themselves include Cre regions.
per_date <- function(metric) {
  x <- input$counts[[metric]]
  vapply(dates,function(day) {
    density <- function(label) {
      ids <- with(catalog,srr[date==day & genotype==label])
      n <- rowSums(x[,ids,drop=FALSE])
      log2((n+.5)/sum(n))
    }
    (density("mut")-density("ctrl"))[position]
  },numeric(nrow(ub)))
}
fields <- c("quiet","quiet_sub","quiet_mono","quiet_di")
lengths <- setNames(lapply(fields,per_date),fields)
dates_matched <- combn(dates,2,simplify=FALSE)
correlations <- do.call(rbind,lapply(fields,function(name) {
  x <- lengths[[name]]
  do.call(rbind,lapply(dates_matched,function(pair)
    data.frame(class=name,r_mean=cor(rowMeans(x),mean_ub),a=pair[1],b=pair[2],
               between_dates=cor(x[,pair[1]],x[,pair[2]]))))
}))
held <- do.call(rbind,lapply(dates_matched,function(a) {
  if (!dates[1] %in% a) return(NULL)
  b <- setdiff(dates,a)
  data.frame(sub=paste(a,collapse=","),mono=paste(b,collapse=","),
   r=cor(rowMeans(lengths$quiet_sub[,a]),rowMeans(lengths$quiet_mono[,b])))
}))
cat("Short vs middle mean r",cor(rowMeans(lengths$quiet_sub),rowMeans(lengths$quiet_mono)),"\n")
print(held)
print(aggregate(between_dates~class,correlations,range))
write_precise(correlations,file.path(out,"length_correlations.tsv"))
write_precise(held,file.path(out,"length_held_out.tsv"))
wide <- data.frame(ub[1:2],do.call(cbind,lengths),check.names=FALSE)
names(wide)[-(1:2)] <- unlist(lapply(fields,function(name) paste(name,dates,sep="|")))
write_precise(wide,file.path(out,"length_unrounded.tsv.gz"))
write_precise(map_digits(wide,4L),file.path(out,"claim3_length_class_maps.tsv.gz"))

# 2. Compare readable high-quality and any-quality whole-bin effects.
# Preserve the rounded proxy and rank equal values in first-appearance
# order before cutting its ranks at interpolated decile boundaries.
hi <- rowMeans(per_date("readable"))
anyq <- rowMeans(per_date("all_anyq"))
table <- join_map(ub,read_review(file.path(out,"claim3_mb_table.tsv.gz")))
ranks <- rank(table$lowq_frac,ties.method="first")
limits <- quantile(ranks,(0:10)/10)
decile <- as.integer(cut(ranks,limits,include.lowest=TRUE))-1L
whole <- data.frame(ub[1:2],whole_readable=hi,whole_any=anyq,mean_ub,decile)
write_precise(whole,file.path(out,"whole.tsv.gz"))
cat("Pearson correlation of whole-bin maps",cor(hi,anyq),", readable versus quiet",cor(hi,mean_ub),"\n")
strata <- do.call(rbind,lapply(c(0,4,8,9),function(k) {
  i <- which(decile==k)
  data.frame(decile=k+1L,n=length(i),ub=mean(mean_ub[i]),r_ac=cor(mean_ub[i],table$ac[i]),
             r_me1=cor(mean_ub[i],table$me1[i]))
}))
print(strata)
write_precise(strata,file.path(out,"low_quality_deciles.tsv"))

# 3. Select the strongest losses and gains. For each other mark, compare
# the tail mean with non-tail bins reweighted to its low-quality deciles.
profiles <- c("H3K27acLate","H3K27me1Late","H3K4me3")
others <- setNames(lapply(profiles,function(mark) join_map(ub,investigator_map(prior,mark))),profiles)
order <- order(mean_ub)
responses <- selected <- list()
for (n in c(20,100)) for (side in c("loss","gain")) {
  i <- if (side=="loss") head(order,n) else tail(order,n)
  included <- seq_along(mean_ub) %in% i
  weights <- tabulate(decile[i]+1L,nbins=10)/length(i)
  selected[[paste(n,side)]] <- data.frame(n,side,whole[i,],weight=weights[decile[i]+1L])
  for (mark in profiles) {
    maps <- others[[mark]]
    for (date in names(maps)[-(1:2)]) {
      values <- maps[[date]]
      reference <- vapply(0:9,function(k) mean(values[decile==k & !included],na.rm=TRUE),0)
      matched <- sum(weights*reference)
      tail_mean <- mean(values[i],na.rm=TRUE)
      responses[[length(responses)+1L]] <- data.frame(tail=side,n,mark,date,tail_mean,matched_ref=matched,
        excess=tail_mean-matched,frac_negative=mean(!is.na(values[i]) & values[i]<0))
    }
  }
}
tail_bins <- do.call(rbind,selected)
print(aggregate(cbind(mean_ub,whole_readable,whole_any)~side+n,tail_bins,mean))
loss <- head(order,100)
cat("Lowest hundred, mean of the other three marks\n")
print(colMeans(table[loss,c("ac","me1","k4")]))
cat("SD of ac",sd(table$ac),"matched ac outside this tail",
    mean(table$ac[decile>=8 & !seq_along(decile) %in% loss]),"\n")
write_precise(tail_bins,file.path(out,"tail_bins.tsv"))
write_precise(do.call(rbind,responses),file.path(out,"claim3_tail_other_marks.tsv"))
cat("Saved length, mappability and tail comparisons to",out,"\n")
