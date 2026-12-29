# 31_panels/historical/section_31o2_domain_candidates.R
# Can the earlier TAD population be reconstructed from the six older IR tracks?
# Unit is one fitted adult domain, mm10 with zero-based, exclusive-end coordinates.
# Inputs are the mariner adult inclusion ratios from 31a2 and the 31b mask.
# Outputs in 31_panels/historical/reconstructed include domains.tsv.gz,
# intersections.tsv.gz, coverage_rules.tsv, merged.tsv and directions.tsv.
# Working directory is research/R
# Rscript 31_panels/historical/section_31o2_domain_candidates.R
#
# Historical reconstruction only. The missing BEDs make the exact
# original filtering code unidentified. The 20% threshold was inferred
# using the surviving count and total width in the July manifest.
# No outcome or hit count from the October runs enters this section.

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "31_panels/historical/reconstructed"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
models <- readRDS("31_panels/tables/homer/mariner_adult_IR.rds")
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
q_limit <- .05
minimum <- .1
coverage_limit <- .2

# 1. The older input itself has no chromosome 1 or 2 records. Its
# adjusted probabilities were fitted on the set available at the time.
# Removing these chromosomes after the paper fit in 31o left different
# calls. Follow the original printed values and preserve excluded rows.
print(models[, .N,by=.(chrom,autosome)])
excluded <- models[autosome==FALSE]
domains <- models[autosome==TRUE,.(id,chrom,start,end,difference=difference_print,q=q_print)]
domains[,category:=fcase(q<q_limit & difference>=minimum,"up",
                         q<q_limit & difference<= -minimum,"down",default="invariant")]
stopifnot(!anyDuplicated(domains,by=bed_key),all(domains$end>domains$start))
write_precise(excluded,file.path(out,"excluded_chromosomes.tsv.gz"))
print(domains[,.(n=.N,bp=sum(end-start)),by=category])

# 2. A comparison domain may share bases with two changed domains.
# Keep the largest single fraction, the sum and the union. Only the
# union counts each base once, and the reciprocal rule used to describe
# the later display in 31a3 answers a different question.
fixed <- domains[category=="invariant"]
changed <- domains[category!="invariant"]
links <- findOverlaps(as_ranges(fixed),as_ranges(changed))
i <- queryHits(links)
j <- subjectHits(links)
pairs <- data.table(id=fixed$id[i],other=changed$id[j],chrom=fixed$chrom[i],
          start=pmax(fixed$start[i],changed$start[j]),end=pmin(fixed$end[i],changed$end[j]),
          width=fixed$end[i]-fixed$start[i],other_width=changed$end[j]-changed$start[j])
pairs[,bp:=end-start]
pairs[,fraction:=bp/width]
pairs[,reciprocal:=pmin(fraction,bp/other_width)]
pairs[,jaccard:=bp/(width+other_width-bp)]
print(pairs[id=="chr13:119490000-119612998"])
write_precise(pairs,file.path(out,"intersections.tsv.gz"))

# 3. Merge intersected spans separately within each invariant domain.
# Keep comparison domains with no intersection in the denominator.
summary <- pairs[,.(single=max(fraction),sum_fraction=sum(fraction),
             reciprocal=max(reciprocal),other_fraction=max(bp/other_width),
             jaccard=max(jaccard),shared_bp=sum(bp),neighbors=.N),by=id]
unions <- reduce(split(as_ranges(pairs),pairs$id))
union_bp <- vapply(unions,function(x) sum(width(x)),integer(1))
summary[,union_fraction:=unname(union_bp[id])/(fixed$end-fixed$start)[match(id,fixed$id)]]
domains <- merge(domains,summary,by="id",all.x=TRUE,sort=FALSE)
metrics <- setdiff(names(summary),"id")
for(name in metrics) {
    missing <- which(is.na(domains[[name]]) & domains$category=="invariant")
    set(domains,i=missing,j=name,value=0)
}
domains[,keep:=category!="invariant" | union_fraction<coverage_limit]
domains[,masked:=hits(domains,mask)]
domains[,used:=keep & !masked]
domains[,version:="inferred 20% invariant coverage"]
setorder(domains,chrom,start,end)
print(domains[, .N,by=.(category,keep,masked)])
write_precise(domains,file.path(out,"domains.tsv.gz"))
write_precise(domains[keep==TRUE,.(n=.N,bp=sum(end-start),masked=sum(masked),
                                  usable=sum(used)),by=category],file.path(out,"directions.tsv"))

# 4. Several possible criteria give the same IDs. Record the ambiguity
# and the closest boundary values on either side. A strict 20% comparison
# with a single changed domain leaves one additional interval in this set.
rules <- data.table(method=c("union_fraction","sum_fraction","single","reciprocal",
              "other_fraction","jaccard","single","reciprocal"),
              threshold=c(.2,.2,.2,.2,.2,.2,.5,.5))
invariant <- domains[category=="invariant"]
summary_by_rule <- rbindlist(lapply(seq_len(nrow(rules)),function(i) {
    key <- rules$method[i]
    limit <- rules$threshold[i]
    score <- invariant[[key]]
    use <- score<limit
    data.table(method=key,limit,n=sum(use),bp=sum((invariant$end-invariant$start)[use]),
           changed_labels=sum(use!=invariant$keep),highest_retained=max(score[use]),
           lowest_excluded=min(score[!use]))
}))
print(summary_by_rule)
write_precise(summary_by_rule,file.path(out,"coverage_rules.tsv"))
all_regions <- merge_bed(domains[keep==TRUE, ..bed_key])
write_precise(all_regions,file.path(out,"merged.tsv"))
cat(nrow(all_regions),"merged intervals spanning",sum(all_regions$end-all_regions$start),
    "bases. Saved files in",out,"\n")
