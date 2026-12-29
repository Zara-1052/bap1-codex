# 65_histones/03_adult/section_65r_class_consistency.R
# Does one preparation or collection date account for the apparent class?
# Unit    A peak file summarized within a fragment rule or collection date.
# Inputs  65p–q sample and chromosome tests, read-count and corrected threshold tables.
# Outputs 65_histones/03_adult/tables/{variant_ranges,sampled_ranges,date_shift,
#         date_ranges,quality_ranges,quality_cutoffs,identity_ranges,chr19_checks}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65r_class_consistency.R

source("shared/precision.R")
out <- "65_histones/03_adult/tables"
ranges <- read.delim(file.path(out,"rederived_auditor_ranges.tsv"))
variants <- read.delim(file.path(out,"variants_chr11_19.tsv"))
files <- read.delim(file.path(out,"class_summary.tsv"))
identity <- read.delim(file.path(out,"identity_best.tsv"))
readcounts <- read.delim(file.path(out,"readcount_identity.tsv"))
mapq <- read.delim(file.path(out,"mapq_autosomes.tsv"))
membership <- read.delim(file.path(out,"boundary_effects.tsv"))
data.table::setDTthreads(1L)

# 1. The 500-site check and the full chr11/19 check have different
# sample sizes. Compare ranges by variant and retain the denominators.
range_fields <- function(d,fields) {
  result <- lapply(fields,function(field) {
    x <- d[[field]]
    data.frame(metric=field,minimum=min(x),maximum=max(x),files=length(x))
  })
  do.call(rbind,result)
}
variants$exact_fraction <- variants$c5_exact/variants$c5_n
variants$within10_fraction <- variants$c5_within10/variants$c5_n
variants$edge_fraction <- variants$edge_both_zero/variants$edge_n
variants$contiguous_fraction <- variants$edge_and_contig/variants$edge_n
fields <- c("c5_n","c5_exact","exact_fraction","within10_fraction","c5_median","c5_sd_log2",
            "c4_single_median","edge_fraction","contiguous_fraction")
by_class <- do.call(rbind,lapply(split(variants,variants$variant),function(d)
  data.frame(variant=d$variant[1],range_fields(d,fields))))
first <- range_fields(ranges,grep("exact|within10|median",names(ranges),value=TRUE))
print(subset(by_class,metric %in% c("c5_exact","c4_single_median","contiguous_fraction")))
write_precise(by_class,file.path(out,"variant_ranges.tsv"))
write_precise(first,file.path(out,"sampled_ranges.tsv"))

# 2. Use Bowtie 2 input and concordant counts separately. A paired
# library can lose reads before alignment and retain most concordant
# pairs. Compare these two rates with the signed pileup discrepancy.
index <- match(mapq$run,readcounts$count_assigned_run)
a <- match(mapq$run,files$assigned_run)
v <- subset(variants,variant=="all_dup")
j <- match(mapq$run,v$run)
stopifnot(all(readcounts$sid[index]==mapq$sid),all(files$sid[a]==mapq$sid),
          all(v$sid[j]==mapq$sid),all(ranges$sid==files$sid))
d <- mapq[c("mark","run","sid","public","n_peaks","mean_rel_diff_all")]
d$date <- readcounts$date[index]
d$input_ratio <- readcounts$realigned_input_over_lab[index]
d$proper_ratio <- readcounts$realigned_proper_over_lab_concordant[index]
d$area_ratio <- v$c4_single_median[j]
d$sampled_shift <- ranges$mean_rel_diff[a]
d$sampled_fewer_q30 <- files$q30_exact[a]<files$all_dup_exact[a]
d$all_fewer_q30 <- mapq$exact_q30<mapq$exact_all
d$all_exact <- mapq$exact_all/mapq$n_peaks
d$q30_exact <- mapq$exact_q30/mapq$n_peaks
date_ranges <- do.call(rbind,lapply(split(d,d$date),function(g) {
  metrics <- range_fields(g,c("input_ratio","proper_ratio","sampled_shift","mean_rel_diff_all",
                              "area_ratio","all_exact","q30_exact"))
  data.frame(date=g$date[1],metrics,sample_q30_fewer=sum(g$sampled_fewer_q30),q30_fewer=sum(g$all_fewer_q30))
}))
print(subset(date_ranges,metric %in% c("proper_ratio","mean_rel_diff_all")))
write_precise(d,file.path(out,"date_shift.tsv"))
write_precise(date_ranges,file.path(out,"date_ranges.tsv"))

# 3. Repeat the MAPQ summaries for the stated inclusive threshold
# and for the subtraction-based historical rule. Preserve ties.
q <- subset(membership,scope=="all" & percent==20L)
by_group <- do.call(rbind,lapply(split(q,q$group),function(z) {
  fields <- grep("median",names(z),value=TRUE)
  data.frame(group=z$group[1],range_fields(z,fields))
}))
cutoff <- subset(membership,scope=="focused")
totals <- grep("(_n$|_closer_|_tied$)",names(cutoff),value=TRUE)
cut_summary <- aggregate(cutoff[totals],cutoff["cutoff"],sum)
print(cut_summary)
write_precise(by_group,file.path(out,"quality_ranges.tsv"))
write_precise(cut_summary,file.path(out,"quality_cutoffs.tsv"))
matches <- rbind(range_fields(identity,c("sd","gap")),range_fields(files,c("identity_sd","runner_up_gap")),
    range_fields(readcounts,c("lab_input_over_spots","proper_closest_ratio")),range_fields(d,c("n_peaks","all_exact","q30_exact")))
print(matches)
write_precise(matches,file.path(out,"identity_ranges.tsv"))

# 4. A preliminary check quoted nine exact areas among 529 chr19
# peaks. Its program is missing. Save every chr19 file and candidate
# population, so the denominator and interquartile interval are visible.
chr19 <- subset(read.delim(file.path(out,"peaks_chr11_19.tsv.gz")),
                chrom=="chr19" & variant=="all_dup")
area_diagnostic <- function(x,selection) {
  ratio <- x$c4[x$sm>0]/x$sm[x$sm>0]
  data.frame(run=x$run[1],sid=x$sid[1],selection,n=nrow(x),exact=sum(x$sm==x$c4),
      p25=unname(quantile(ratio,.25)),median=median(ratio),p75=unname(quantile(ratio,.75)))
}
smoke <- do.call(rbind,lapply(split(chr19,chr19$run),function(x)
   rbind(area_diagnostic(x,"all"),area_diagnostic(subset(x,!split & contig),"single"))))
print(subset(smoke,n==529))
write_precise(smoke,file.path(out,"chr19_checks.tsv"))
cat("Saved file, date and quality summaries in",out,"\n")
