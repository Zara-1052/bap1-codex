# 86_chemical_balance/section_86g_all_gain_peaks.R
# Is a supported DNA increase more frequent in full H2AK119ub gain peaks?
# Unit: one tested peak, whether or not all eight H shares can be computed.
# Inputs: 86a full peak effects and calls, 09c total modification limits.
# Outputs: 86_chemical_balance/tables/{peak_counts,peak_odds,odds_omissions}.tsv
# Working directory: research/R
# Rscript 86_chemical_balance/section_86g_all_gain_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/pool_changes.R")
peaks <- read_chemistry("peaks")
genes <- read_chemistry("genes")
equivalence <- read.delim("09_endpoint_effects/tables/equivalence.tsv")
marks <- c("M","H","T")
point_tie <- 1e-7

# 1. Use the full adult family here. Restricting to the later mask
# or requiring a defined share changes the denominator. Compare the
# direction of the point estimate with an edgeR call at q < .05.
counts <- bind_rows(lapply(marks,function(k) {
  data.frame(peak=peaks$Annotation,effect=pool_mean(peaks,k),call=peaks[[paste0("call_",k)]]) %>%
      group_by(peak) %>% summarise(term=k,n=n(),positive=sum(effect>point_tie),negative=sum(effect< -point_tie),
                            up=sum(call==1),down=sum(call== -1),.groups="drop")
}))
print(counts)
write_precise(counts,file.path(chemistry_tables,"peak_counts.tsv"))

# 2. Count increases in the gain peaks and in peaks below the cutoff.
# Omit a chromosome without reassigning significance in the remaining
# rows. Compute the jackknife for log odds before exponentiating.
compare_marks <- function(k) {
  up <- peaks[[paste0("call_",k)]]==1
  margin <- bind_rows(lapply(c("none",autosomes),function(chr) {
    keep <- peaks$chrom!=chr
    a <- keep & peaks$Annotation=="K119ub_Up"
    b <- keep & peaks$Annotation=="K119ub_Invariant"
    data.frame(term=k,omitted=chr,agree=sum(a & up),n=sum(a),ref_agree=sum(b & up),ref_n=sum(b))
  }))
  margin$OR <- with(margin,(agree*(ref_n-ref_agree))/((n-agree)*ref_agree))
  half <- qt(.975,18)*18/sqrt(19)*sd(log(margin$OR[-1]))
  result <- margin[1,setdiff(names(margin),"omitted")]
  result$lo <- result$OR*exp(-half)
  result$hi <- result$OR*exp(half)
  list(estimate=result,all=margin)
}
odds <- lapply(marks,compare_marks)
effects <- bind_rows(lapply(odds,"[[","estimate"))
print(effects)
write_precise(effects,file.path(chemistry_tables,"peak_odds.tsv"))
write_precise(bind_rows(lapply(odds,"[[","all")),file.path(chemistry_tables,"odds_omissions.tsv"))

# 3. Separately inspect the genes where the two form-specific calls
# point in opposite directions. A small mean total change does not
# put every gene within the one-point equivalence margin.
fixed <- filter(equivalence,version=="restored",margin==1)
stopifnot(sum(genes$oppose)==fixed$n)
print(fixed)
cat(nrow(peaks),"tested peaks. Saved observed counts and odds in",chemistry_tables,"\n")
