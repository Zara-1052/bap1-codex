# 65_histones/06_development/section_65z4_summit_share.R
# Does the change in a whole peak also occur inside its own summit?
# Unit    One developmentally defined group of parent-summit pairs
#         measured separately in each adult library.
# Inputs  65y3 counts for full peaks and tied-address-excluded summits.
# Outputs 65_histones/06_development/tables/{summit_share,summit_samples,
#         summit_components}.tsv and summit_support.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65z4_summit_share.R

source("65_histones/06_development/fixed_contrasts.R")
source("shared/precision.R")
out <- "65_histones/06_development/tables"
d <- read.delim(file.path(out,"counts.tsv.gz"))
samples <- sample_order(read.delim(file.path(out,"libraries.tsv")),"lab_six")
ctrl <- samples$condition=="control"
days <- samples$collection_date[ctrl]
data.table::setDTthreads(1L)

# 1. This comparison requires a peak wider than the summit and a
# summit wholly inside its parent. Trace exclusions by the original
# row ID. Both measurements use the same physical fragment counts.
summit <- subset(d,region=="summit")
full <- subset(d,region=="full")
stopifnot(!anyDuplicated(full$dev_id),!anyDuplicated(summit$dev_id))
full <- full[match(summit$dev_id,full$dev_id),]
stopifnot(identical(full$group,summit$group),identical(full$chrom,summit$chrom),
          all(summit$end-summit$start==401L))
support <- data.frame(summit[c("dev_id","chrom","group")],peak_start=full$start,peak_end=full$end,
        summit_start=summit$start,summit_end=summit$end,
        contained=full$start<=summit$start & full$end>=summit$end,wider=full$width>401L)
keep <- support$contained & support$wider
print(table(support$group,keep))
write_precise(support,file.path(out,"summit_support.tsv.gz"))
core <- as.matrix(summit[keep,samples$sample])
whole <- as.matrix(full[keep,samples$sample])
stopifnot(all(whole>=core))

# 2. Take the ratio of summed counts. Highly covered peaks receive
# more weight. The odds version uses the remaining peak bases as the
# denominator. Both outcomes are measured within a single library.
measure <- function(x,key) {
  a <- colSums(core[x,,drop=FALSE])
  b <- colSums(whole[x,,drop=FALSE])
  stopifnot(all(b>a),all(a>0))
  data.frame(arm=key,sample=samples$sample,core=a,whole=b,
             share=100*a/b,odds=log2(a/(b-a)))
}
compare <- function(contrast) {
  groups <- group_masks(full[keep,],contrast)
  query <- measure(groups$group,"group")
  reference <- measure(groups$others,"others")
  components <- data.frame(contrast,rbind(query,reference))
  summaries <- observations <- list()
  for (metric in c("share","odds")) {
    levels <- rbind(group=query[[metric]],others=reference[[metric]])
    levels <- rbind(levels,difference=levels[1,]-levels[2,])
    for (arm in rownames(levels)) {
      v <- levels[arm,]
      e <- v[!ctrl]-v[ctrl]
      day <- tapply(e,days,mean)
      stopifnot(length(day)==4L)
      half <- qt(.975,3L)*sd(day)/2
      key <- paste(metric,arm)
      summaries[[key]] <- data.frame(contrast,metric,arm,n=sum(groups$group),ref_n=sum(groups$others),
          ctrl=mean(v[ctrl]),mut=mean(v[!ctrl]),effect=mean(e),pair_min=min(e),pair_max=max(e),
          date_mean=mean(day),lo=mean(day)-half,hi=mean(day)+half)
      observations[[key]] <- data.frame(contrast,metric,arm,sample=samples$sample,signal=v)
    }
  }
  list(components=components,sample=do.call(rbind,observations),summary=do.call(rbind,summaries))
}
normal_loss <- compare("dn")
print(subset(normal_loss$summary,metric=="share"))
results <- list(compare("up"),normal_loss,compare("up_vs_dn"))
write_precise(do.call(rbind,lapply(results,"[[","components")),file.path(out,"summit_components.tsv"))
write_precise(do.call(rbind,lapply(results,"[[","sample")),file.path(out,"summit_samples.tsv"))
write_precise(do.call(rbind,lapply(results,"[[","summary")),file.path(out,"summit_share.tsv"))
cat("Saved ratios and summed counts in",out,"\n")
