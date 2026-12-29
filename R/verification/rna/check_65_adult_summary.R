# Rscript verification/rna/check_65_adult_summary.R (mariner_env).
# Use original public-summary rows for the ranges. Check displayed
# coordinates against the actual coverage profile and printed values.
source("verification/rna/adult_histone_checks.R")
figures <- file.path(dirname(adult),"figures")
v <- read_adult("variants_chr11_19.tsv",review)
v$exact_fraction <- v$c5_exact/v$c5_n
v$within10_fraction <- v$c5_within10/v$c5_n
v$edge_fraction <- v$edge_both_zero/v$edge_n
v$contiguous_fraction <- v$edge_and_contig/v$edge_n
s <- read_adult("variant_ranges.tsv")
for (variant in unique(s$variant)) {
  x <- s[s$variant==variant,]
  d <- v[v$variant==variant,x$metric]
  ref <- data.frame(metric=names(d),minimum=vapply(d,min,numeric(1)),
                    maximum=vapply(d,max,numeric(1)),files=nrow(d))
  check(x[names(ref)],ref,paste("variant bounds",variant))
}
x <- read_adult("sampled_ranges.tsv")
d <- read_adult("rederived_auditor_ranges.tsv",review)[x$metric]
check(x,data.frame(metric=names(d),minimum=vapply(d,min,numeric(1)),
                   maximum=vapply(d,max,numeric(1)),files=nrow(d)),"sampled ranges")
m <- read_adult("mapq_autosomes.tsv",review)
r <- read_adult("readcount_identity.tsv",review)
library <- read_adult("date_shift.tsv")
z <- match(library$run,m$run)
w <- match(library$run,r$count_assigned_run)
d <- data.frame(mark=m$mark[z],run=m$run[z],sid=m$sid[z],public=m$public[z],
   n_peaks=m$n_peaks[z],date=r$date[w],all_exact=m$exact_all[z]/m$n_peaks[z],
   q30_exact=m$exact_q30[z]/m$n_peaks[z],mean_rel_diff_all=m$mean_rel_diff_all[z],
   input_ratio=r$realigned_input_over_lab[w],proper_ratio=r$realigned_proper_over_lab_concordant[w])
check(library[names(d)],d,"per-file alignment and maximum contrasts")
rates <- read_adult("fragment_rates.tsv",figures)
check(rates[c("run","variant","percent","rate")],
      data.frame(run=v$run,variant=v$variant,percent=100*v$exact_fraction,rate=100*v$within10_fraction),
      "all variant plot points",key=c("run","variant"))
shift <- read_adult("relative_shift.tsv",figures)
check(shift[c("run","excess","mean_shift")],data.frame(run=d$run,excess=100*(d$proper_ratio-1),
      mean_shift=100*d$mean_rel_diff_all),"all depth plot points")
date <- read_adult("date_ranges.tsv")
original <- subset(date,metric=="proper_ratio")
check(round65(original[c("minimum","maximum")],c("minimum","maximum"),4),
      data.frame(minimum=c(.9980,.9980,.9974,.9979,1.0077,1.0029),
                 maximum=c(.9983,.9985,.9984,.9982,1.0084,1.0035)),"printed proper ratios")
quality <- read_adult("mapq_by_run.tsv")
old <- subset(quality,scope=="all" & percent==20L)
check(old[c("group","historical_n","historical_closer_all","historical_closer_cut")],
    data.frame(group=c("2025-04-01","other"),historical_n=c(1899,7238),
              historical_closer_all=c(1898,7226),historical_closer_cut=c(0,7)),
    "historical April contrast",key="group")
cutoff <- read_adult("quality_cutoffs.tsv")
check(cutoff[c("cutoff","historical_n","historical_closer_all","historical_closer_cut")],
      data.frame(cutoff=c(1,2,10,30),historical_n=c(44,520,822,975),
                 historical_closer_all=c(44,518,822,975),historical_closer_cut=c(0,2,0,0)),
      "historical lower cutoffs")
p <- read_adult("tied_bases.tsv")
fr <- read_adult("tied_fragments.tsv")
depth <- findInterval(p$position,sort(fr$left))-findInterval(p$position,sort(fr$left+fr$span))
r <- read_adult("seacr_class_verify.tsv.gz",file.path(replay,"verify_bams"))
r <- subset(r,variant=="all_dup" & sid=="mut3" & draw==p$draw[1])
stopifnot(nrow(r)==1L,nrow(fr)==r$pairs,nrow(p)==r$end-r$start,max(depth)==r$height,sum(depth)==r$area)
check(p[c("position","depth","reported","maximum")],data.frame(position=r$start:(r$end-1L),
      depth=depth,reported=p$position>=r$rs & p$position<r$re,maximum=depth==r$mx),
      "full tied-peak display")
# The tied-profile addition must leave all prior checked outputs unchanged.
for (file in c("read_one_rows","boundary_rows","read_one_summary","boundary_summary")) {
  name <- paste0(file,".tsv")
  check(read_adult(name),read_adult(name,file.path(replay,"read_one_first")),paste("repeated",file))
}
# Recover the preliminary 9/529 count from the archived chr19 table,
# without assuming an undocumented selection rule for its quartiles.
d <- subset(read_adult("peaks_chr11_19.tsv.gz",review),variant=="all_dup" & chrom=="chr19")
smoke <- subset(read_adult("chr19_checks.tsv"),selection=="all")
x <- split(d,d$run)
reference <- do.call(rbind,lapply(x,function(y) {
  ratio <- y$c4[y$sm>0]/y$sm[y$sm>0]
  data.frame(run=y$run[1],n=nrow(y),exact=sum(y$c4==y$sm),
             p25=quantile(ratio,.25),median=median(ratio),p75=quantile(ratio,.75))
}))
check(smoke[names(reference)],reference,"overlap with preliminary area test",key="run")
evidence("summary")
