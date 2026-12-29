# 65_histones/02_crossmark/section_65i2_dropped_peaks.R
# Could the default filter account for missing control peaks?
# Unit    One candidate BED row, including absent tests.
# Inputs  65i laboratory memberships, 65h4 autosomal H3K27me3 counts.
# Outputs 65_histones/02_crossmark/tables/{dropped_summary,dropped_chromosomes,
#         filter_limits,filter_distribution}.tsv and filter_rows.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65i2_dropped_peaks.R

source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
candidates <- read.delim(file.path(out,"candidate_rows.tsv.gz"))
lab <- read.delim(file.path(out,"lab_rows.tsv.gz"))
libraries <- read.delim(file.path(out,"library_sizes.tsv"))
q15 <- readRDS(file.path(out,"q15.rds"))
q0 <- readRDS(file.path(out,"q0.rds"))

# 1. Are the missing rows explained by width, contig or blacklist?
# The early width screen used BED width, before the one-base shift.
# Compare the two signs only on tested rows with both measurements.
describe_missing <- function(b) {
  d <- lab[lab$analysis==b$analysis[1],]
  dropped <- b[!b$kept,]
  kept <- b[b$kept,]
  removed <- subset(dropped,!blacklisted & canonical)
  width <- quantile(dropped$width_bed,c(0,.25,.5,.75,.9,.95,.99,1),names=FALSE)
  data.frame(analysis=b$analysis[1],n=nrow(b),dropped=nrow(dropped),
    w_min=width[1],w25=width[2],w50=width[3],w75=width[4],w90=width[5],w95=width[6],
    w99=width[7],w_max=width[8],min_kept=min(kept$width_bed),
    short_kept=sum(kept$width_bed<500),long_dropped=sum(dropped$width_bed>=500),
    duplicate_keys=sum(duplicated(b$peak_id)),blacklist_dropped=sum(dropped$blacklisted),
    blacklist_kept=sum(kept$blacklisted),canonical_remaining=nrow(removed),
    remaining_min=min(removed$width_bed),remaining_median=median(removed$width_bed),
    remaining_max=max(removed$width_bed),sign_conflict=sum(d$disagree),
    max_conflict=max(abs(d$Fold[d$disagree])),significant=sum(d$disagree & d$significant),
    median_gap=median(d$Fold-d$dConc),correlation=cor(d$Fold,d$dConc))
}
summaries <- do.call(rbind,lapply(split(candidates,candidates$analysis),describe_missing))
print(summaries[c("analysis","dropped","blacklist_dropped","canonical_remaining","sign_conflict","significant")])
by_chr <- as.data.frame(with(subset(candidates,!kept),table(analysis,chrom)))
write_precise(summaries,file.path(out,"dropped_summary.tsv"))
write_precise(by_chr,file.path(out,"dropped_chromosomes.tsv"))

# 2. Among nonblacklisted control H3K27ac peaks, compare the
# strongest H3K27me3 library at every site. Rank ties by midrank.
# The denominator includes both kept and dropped candidate rows.
me3 <- libraries[libraries$mark=="H3K27me3",]
eligible <- subset(candidates,analysis=="K27me3_inK27ac" & autosomal & !blacklisted)
filter_rows <- function(coordinate) {
  first <- q15[[coordinate]][eligible$peak_id,me3$sample]
  all <- q0[[coordinate]][eligible$peak_id,me3$sample]
  width <- eligible$width_bed+as.integer(coordinate=="lab")
  maximum <- apply(first,1,max)
  depth <- me3$frag_autosomal_all
  normalized <- sweep(all,2,mean(depth)/depth,"*")
  data.frame(coordinate,peak_id=eligible$peak_id,in_lab=eligible$kept,w=width,
     max_me3=maximum,max_me3_per_kb=maximum/width*1000,rank_max=rank(maximum)/nrow(first),
     max_raw_q0=apply(all,1,max),max_norm_q0=apply(normalized,1,max))
}
rows <- rbind(filter_rows("lab"),filter_rows("bed"))
print(head(subset(rows,coordinate=="lab" & !in_lab)))
write_precise(rows,file.path(out,"filter_rows.tsv.gz"))

# 3. If a simple cutoff explains the omissions it should flag the
# missing peaks and spare the retained ones. Evaluate each proposition
# directly, including the maximum observed in the Q15 omissions.
thresholds <- function(d) {
  classify <- function(field,limit,inclusive=FALSE) {
    flag <- if (inclusive) d[[field]]<=limit else d[[field]]<limit
    data.frame(coordinate=d$coordinate[1],field,limit,inclusive,
      dropped=sum(!d$in_lab),flag_dropped=sum(!d$in_lab & flag),
      kept=sum(d$in_lab),flag_kept=sum(d$in_lab & flag))
  }
  rbind(classify("max_raw_q0",1),classify("max_raw_q0",2),classify("max_raw_q0",3),
        classify("max_norm_q0",1),classify("max_norm_q0",1.5),
        classify("max_me3",max(d$max_me3[!d$in_lab]),TRUE))
}
limits <- do.call(rbind,lapply(split(rows,rows$coordinate),thresholds))
print(limits)
write_precise(limits,file.path(out,"filter_limits.tsv"))
distribution <- function(d) {
  fields <- c("max_me3","max_me3_per_kb","w","rank_max","max_raw_q0","max_norm_q0")
  do.call(rbind,lapply(fields,function(field) {
    x <- d[[field]]
    limits <- quantile(x,c(0,.05,.5,.9,.95,1),names=FALSE)
    data.frame(coordinate=d$coordinate[1],kept=d$in_lab[1],field,n=length(x),mean=mean(x),
      sd=sd(x),min=limits[1],p05=limits[2],p50=limits[3],p90=limits[4],p95=limits[5],max=limits[6])
  }))
}
spread <- do.call(rbind,lapply(split(rows,rows[c("coordinate","in_lab")]),distribution))
write_precise(spread,file.path(out,"filter_distribution.tsv"))
cat("Saved all filter comparisons in",out,"\n")
