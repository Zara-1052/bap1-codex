# 29_contacts/section_29p04_event_frequencies.R
# Do active P7 contacts identify a group with more adult H3K27me3 acquisitions?
# Unit    a summit with or without each annotation, uncertainty by whole chromosome
# Inputs  29p03 assignment table and 29j01 per-summit signals
# Outputs 29_contacts/tables/ events_annotations_summary.tsv, sampled chromosomes and counts
# Working directory research/R
# Rscript 29_contacts/section_29p04_event_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_polycomb/event_rates.R")
source("shared/precision.R")
out <- "29_contacts/tables"
sites <- joint_sites()
locations <- fread(file.path(out,"events_all_annotations.tsv.gz"),na.strings=c("NA",""))
flags <- c("coding","noncoding_only","outside","lnc","promoter","nc_tss","lnc_tss",
           "bait","pif","active_pif","pif_or_bait","pif_window","active_pif_window")
marks <- c("me3_d","ring_d","k36me2_d")
index <- match(locations$landmark,sites$landmark)
stopifnot(!anyNA(index),!anyDuplicated(index),length(index)==nrow(sites),
          all(locations$relative_new==sites$relative_new[index]))
fields <- c("cgi",marks)
d <- cbind(locations,sites[index,..fields])

# 29p04.1  Contrast rates of acquisition at P7 partners and elsewhere ----
# Relative acquisition means the summit is newly in the adult mutant
# consensus. Each gain contributes once regardless of how many bait
# interactions it had. The two observed risk denominators differ.
print(d[,.(events=sum(relative_new),n=.N,rate=mean(relative_new)),by=active_pif])
# The chromosome sample multiplicities are held fixed across measures.
# Use the original PCG64 generator for the 10,000 draws.
weights <- chromosome_draws(d$chrom,551944L,10000L)
main <- event_comparison(d$chrom,d$active_pif,d$relative_new,"active_pif","all",weights)
print(main)

# 29p04.2  Change the annotation or the genomic population ----
# Chromosome 9 motivated the analysis. The distal restriction removes
# both islands and sites within 2 kb of an annotated TSS. When all
# remaining sites share a label there is no comparison group.
groups <- list(all=d,no_chr9=d[chrom!="chr9"],distal=d[!promoter & !cgi])
draws <- list(all=weights)
summaries <- chromosome_counts <- skipped <- list()
for (scope in names(groups)) {
  x <- groups[[scope]]
  if (scope!="all") draws[[scope]] <- chromosome_draws(x$chrom,551944L,10000L)
  for (annotation in flags) {
    case <- x[[annotation]]
    label <- paste(scope,annotation,sep="_")
    if (!any(case) || all(case)) {
      skipped[[label]] <- data.table(subset=scope,endpoint=annotation,n=nrow(x),n_case=sum(case))
      next
    }
    chromosome_counts[[label]] <- x[,.(subset=scope,endpoint=annotation,n=.N,
       n_case=sum(get(annotation)),events_case=sum(get(annotation) & relative_new),
       events_other=sum(!get(annotation) & relative_new)),by=chrom]
    result <- event_comparison(x$chrom,case,x$relative_new,annotation,scope,draws[[scope]])
    result$control_subset_n <- result$n_case-result$events_case
    result$control_n <- sum(!x$relative_new)
    result$new_n <- sum(x$relative_new)
    # Track medians are mutant minus control mean log2(1+signal).
    # The original signal table also stored its medians in float32.
    for (mark in marks) {
      result[[paste0(mark,"_present")]] <- float32(median(x[[mark]][case]))
      result[[paste0(mark,"_absent")]] <- float32(median(x[[mark]][!case]))
    }
    summaries[[label]] <- result
  }
}
rates <- rbindlist(summaries)
print(rates[subset=="all",.(endpoint,events_case,n_case,events_other,n_other,rr,rr_lo,rr_hi)])
print(rbindlist(skipped))
saveRDS(draws,file.path(out,"annotation_draws.rds"))
fwrite(rbindlist(skipped),file.path(out,"annotation_no_comparison.tsv"),sep="\t")
fwrite(rbindlist(chromosome_counts),file.path(out,"annotation_by_chromosome.tsv"),sep="\t")
write_precise(rates,file.path(out,"events_annotations_summary.tsv"))
cat(sprintf("Saved %d rate comparisons in %s/events_annotations_summary.tsv\n",nrow(rates),out))
