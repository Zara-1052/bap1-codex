# 65_histones/03_adult/section_65q_mapping_quality.R
# Are observed peak heights closer to all fragments or to high-MAPQ fragments?
# Unit    One SEACR maximum over a reported high region, on every autosome.
# Inputs  65o point maxima and 65n assignments, without any sampling.
# Outputs 65_histones/03_adult/tables/{mapq_autosomes,mapq_thresholds}.tsv,
#         autosome_peaks.tsv.gz and lower_cutoffs.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65q_mapping_quality.R

source("shared/precision.R")
out <- "65_histones/03_adult/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
read_counts <- read.delim(file.path(out,"readcount_map.tsv"))
focused <- c("SRR37101558","SRR37101543","SRR37101573")
data.table::setDTthreads(1L)

# 1. Compare the full height with the maximum left after requiring
# both mates to reach Q30. Their difference measures the drop in
# maximum height. The maximizing base itself can change.
altitudes <- function(run) {
  record <- readRDS(file.path(out,"pileups",paste0(run,".rds")))
  d <- record$maxima
  d$run <- run
  d$public <- record$library$public_name
  d$all <- d$all_dup
  d$q30 <- d$all_dup_q30
  d$c5 <- d$maxsig
  d$share <- ifelse(d$all>0,1-d$q30/pmax(d$all,1L),0)
  stopifnot(all(d$all>=d$q30),all(d$c5>0),all(d$sid==record$expected))
  d
}
records <- setNames(lapply(libraries$run,altitudes),libraries$run)
fields <- c("mark","sid","run","public","chrom","line","rs","re","c5","all","q30","share")
peaks <- do.call(rbind,lapply(records,function(d) d[fields]))
write_precise(peaks,file.path(out,"autosome_peaks.tsv.gz"))
print(head(subset(records[[focused[1]]],share>=.2,select=c(chrom,rs,re,c5,all,q30,share))))

# 2. The historical verifier classified peaks using 1 minus the
# retained fraction. Section 65q2 counts exact boundary ties separately.
# A zero filtered height is replaced by one only for the finite ratio.
stratum <- function(d,pct) {
  selected <- d[d$share>=pct/100,]
  full <- abs(selected$c5-selected$all)
  high <- abs(selected$c5-selected$q30)
  values <- data.frame(n=nrow(selected),median_c5_over_all=median(selected$c5/selected$all),
      median_c5_over_q30=median(selected$c5/pmax(selected$q30,1L)),
      closer_to_all=sum(full<high),closer_to_q30=sum(high<full))
  names(values) <- paste0("share",pct,"_",names(values))
  values
}
one_run <- function(d) {
  changes <- d$all!=d$q30
  values <- data.frame(d[1,c("mark","sid","run","public")],n_peaks=nrow(d),
      exact_all=sum(d$all==d$c5),exact_q30=sum(d$q30==d$c5),
      peaks_where_all_ne_q30=sum(changes),of_those_c5_eq_all=sum(changes & d$all==d$c5),
      of_those_c5_eq_q30=sum(changes & d$q30==d$c5),mean_rel_diff_all=mean((d$all-d$c5)/d$c5))
  cbind(values,stratum(d,10),stratum(d,20),stratum(d,30))
}
summary <- do.call(rbind,lapply(records,one_run))
print(summary[c("public","n_peaks","exact_all","exact_q30","share20_n","share20_closer_to_all")])
write_precise(summary,file.path(out,"mapq_autosomes.tsv"))

# 3. A weaker cutoff can leave the Q30-sensitive peaks unchanged.
# The follow-up examined three libraries. In this version flooring
# the all-fragment maximum also changes how zero maxima are classified.
lower <- do.call(rbind,lapply(records[focused],function(d) d[c(fields,"q1","q2","q10")]))
write_precise(lower,file.path(out,"lower_cutoffs.tsv.gz"))
compare_threshold <- function(d,cutoff) {
  kept <- d[[paste0("q",cutoff)]]
  loss <- 1-kept/pmax(d$all,1L)
  eligible <- loss>=.2
  full <- abs(d$c5-d$all)
  high <- abs(d$c5-kept)
  data.frame(d[1,c("mark","sid")],cutoff,n_peaks=nrow(d),
     exact_all=sum(d$all==d$c5),exact_cut=sum(kept==d$c5),stratum_n=sum(eligible),
     closer_all=sum(eligible & full<high),closer_cut=sum(eligible & high<full),
     median_c5_over_cut=median(d$c5[eligible]/pmax(kept[eligible],1L)))
}
tests <- do.call(rbind,lapply(records[focused],function(d)
  do.call(rbind,lapply(c(1L,2L,10L,30L),function(q) compare_threshold(d,q)))))
print(aggregate(cbind(stratum_n,closer_all,closer_cut)~cutoff,tests,sum))
write_precise(tests,file.path(out,"mapq_thresholds.tsv"))
cat("Saved maxima for",nrow(peaks),"autosomal peaks and three lower-threshold checks in",out,"\n")
