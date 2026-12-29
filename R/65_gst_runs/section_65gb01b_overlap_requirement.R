# 65_gst_runs/section_65gb01b_overlap_requirement.R
# Could the 54 unmatched August intervals come from joining touching BEDs?
# Unit    One consensus region supported by at least two adult libraries.
# Inputs  65gb01 sample paths, adult consensus and unmatched August intervals.
# Outputs 65_gst_runs/tables/overlap_consensus.rds, touching_intervals.tsv,
#         strict_consensus_summary.tsv and support_comparison.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gb01b_overlap_requirement.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dplyr)
})
source("65_gst_runs/input_tables.R")
peaks <- read_gst("consensus_inputs.tsv")
unmatched <- read_gst("august_unmatched.tsv")
contact <- read_gst("adult_consensus.rds")
aug <- read_results("aug",key)
feb <- read_results("feb",key)
gr <- function(x) GRanges(x$chrom,IRanges(start=x$start+1L,end=x$end))

# 1. A shared BED endpoint contributes no bases in common. Here the
# requirement is one shared base, including through chains of peaks.
# This sensitivity uses original peak files, independently of the
# component labels and support counts from 65gb01.
sample_peaks <- lapply(peaks$Peaks,function(path) {
  d <- data.table::fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
  gr(d)
})
all_peaks <- unlist(GRangesList(sample_peaks),use.names=FALSE)
strict <- reduce(all_peaks,min.gapwidth=0L)
support <- integer(length(strict))
for (lib in sample_peaks) support <- support + overlapsAny(strict,lib)
keep <- support>=2L
consensus <- data.frame(chrom=as.character(seqnames(strict))[keep],start=start(strict)[keep]-1L,
                        end=end(strict)[keep],n=support[keep])
# August retained the numeric BED endpoints. Test the keys directly.
key_text <- function(d) paste(d$chrom,d$start,d$end,sep="/")
a <- data.frame(chrom=aug$seqnames,start=aug$start,end=aug$end)
consensus$in_aug <- key_text(consensus) %in% key_text(a)
i <- match(key_text(a),key_text(consensus))
if (anyNA(i)) {print(head(a[is.na(i),])); stop("Unmatched August coordinates")}
stopifnot(!anyDuplicated(i))
print(table(consensus$in_aug))
saveRDS(consensus,file.path(run_tables,"overlap_consensus.rds"))

# 2. Trace each gained match to the larger touching component. A
# shared end does not prove which historical command made a peak.
# Retain this as a diagnostic for the reported table.
missing_aug <- data.frame(chrom=unmatched$seqnames,start=unmatched$start,end=unmatched$end)
h <- findOverlaps(gr(missing_aug),gr(contact),type="within")
stopifnot(length(h)==nrow(unmatched),identical(queryHits(h),seq_len(nrow(unmatched))))
larger <- contact[subjectHits(h),]
details <- cbind(missing_aug,strict_support=consensus$n[match(key_text(missing_aug),key_text(consensus))],
                 merged_start=larger$start,merged_end=larger$end,merged_support=larger$n)
details$extra_left <- details$start-details$merged_start
details$extra_right <- details$merged_end-details$end
stopifnot(all(details$extra_left+details$extra_right>0))
print(head(details))
write_precise(details,file.path(run_tables,"touching_intervals.tsv"))

# 3. Which source claims change under strict overlap? February
# contributes a single 1-based midpoint. Preserve both denominators.
mid <- (feb$start+feb$end)%/%2L
centers <- GRanges(feb$seqnames,IRanges(mid,width=1L))
summarise_set <- function(x,label) {
  data.frame(merge=label,n=nrow(x),aug_match=sum(x$in_aug),
             aug_unmatched=nrow(aug)-sum(x$in_aug),percent_kept=100*sum(x$in_aug)/nrow(x),
             median_width=median(x$end-x$start),feb_in=sum(overlapsAny(centers,gr(x))))
}
summary <- bind_rows(summarise_set(contact,"touching"),summarise_set(consensus,"overlapping"))
print(summary)
profiles <- bind_rows(contact %>% dplyr::select(chrom,start,end,n,in_aug) %>% mutate(merge="touching"),
                      consensus %>% mutate(merge="overlapping")) %>%
  group_by(merge,in_aug) %>%
  summarise(regions=n(),median_width=median(end-start),median_support=median(n),.groups="drop")
print(profiles)
write_precise(summary,file.path(run_tables,"strict_consensus_summary.tsv"))
write_precise(profiles,file.path(run_tables,"support_comparison.tsv"))
cat("Saved the membership of both merge rules in",run_tables,"\n")
