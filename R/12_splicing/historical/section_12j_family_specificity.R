# 12_splicing/historical/section_12j_family_specificity.R
# Why did the earliest Dnmt3a junction test reject the proposed long junction?
# Unit    Annotated transcript supporting one retained splice, then one library.
# Inputs  12c annotated exon junctions, coding families and BAM read counts.
# Outputs 12_splicing/historical/{junction_members,junction_rules,junction_support}.tsv.
# From research/R run   Rscript 12_splicing/historical/section_12j_family_specificity.R

source("shared/precision.R")
input <- "12_splicing/tables"
out <- "12_splicing/historical"
transcripts <- read.delim(file.path(input,"dnmt3a_transcript_annotation.tsv"))
edges <- read.delim(file.path(input,"dnmt3a_junction_annotation.tsv"))
counts <- read.delim(file.path(input,"dnmt3a_isoform_junctions_per_sample.tsv"))
long <- transcripts$transcript_id[transcripts$long_full_length]
short <- transcripts$transcript_id[transcripts$short_full_length]

# 1. The original assertion required exact equality to the two
# complete long transcripts. Identify any other transcript sharing
# this pair of exon boundaries. Both endpoints are needed.
choose <- edges[edges$diagnostic_long | edges$diagnostic_short,]
stopifnot(nrow(choose)==2L,sum(choose$diagnostic_long)==1L,sum(choose$diagnostic_short)==1L)
members <- rules <- list()
for (i in 1:2) {
  edge <- choose[i,]
  name <- if (edge$diagnostic_long) "long" else "short"
  required <- if (edge$diagnostic_long) long else short
  excluded <- if (edge$diagnostic_long) short else long
  ids <- strsplit(edge$transcript_ids,",",fixed=TRUE)[[1]]
  matched <- match(ids,transcripts$transcript_id)
  stopifnot(!anyNA(matched),!anyDuplicated(ids))
  members[[name]] <- data.frame(family=name,edge[c("chrom","intron_start","intron_end")],
             transcripts[matched,],row.names=NULL)
  rules[[name]] <- data.frame(family=name,observed=length(ids),required=length(required),
        extra=length(setdiff(ids,required)),other_full=length(intersect(ids,excluded)),
        exact=setequal(ids,required),all_required=all(required %in% ids),
        family_supported=all(required %in% ids) & !length(intersect(ids,excluded)))
}
detail <- do.call(rbind,members)
decisions <- do.call(rbind,rules)
print(detail)
print(decisions)
write_precise(detail,file.path(out,"junction_members.tsv"))
write_precise(decisions,file.path(out,"junction_rules.tsv"))

# 2. Dropping the failed equality does not make this junction
# uniquely diagnostic. Compare the actual support with 12c's stricter
# junction sets. The latter use other coordinates and their own counts.
support <- data.frame(sample=counts$sample,condition=counts$condition,
       long_associated=counts$long_diagnostic_BAM_fragments,
       strict_long_set=counts$strict_long_BAM_fragments,
       short_associated=counts$short_diagnostic_BAM_fragments,
       strict_short_set=counts$strict_short_BAM_fragments)
print(aggregate(support[3:6],support["condition"],sum))
write_precise(support,file.path(out,"junction_support.tsv"))
cat("Saved historical criteria and measured support in",out,"\n")
