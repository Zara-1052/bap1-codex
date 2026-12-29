# 67_snp_blocks/earlier/section_67p13_restricted_positions.R
# Historical analysis. Did the first k6 screen cover the same linked region?
# Unit    An observed library-Mb, then the deepest eligible assay per animal
# Inputs  67p2–5 on both the earlier observations and later all-site series
# Outputs 67_snp_blocks/earlier/{position_support,call_changes,animal_changes,test_changes,atac_changes}.tsv
# From research/R in mariner_env run   Rscript 67_snp_blocks/earlier/section_67p13_restricted_positions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "67_snp_blocks/earlier"
early <- file.path(out,"restricted")
complete <- "67_snp_blocks/regional"
windows <- function(folder,series) read.delim(file.path(folder,series,"window_calls.tsv.gz"))
shared <- windows(complete,"s11")
restricted <- windows(early,"k6")
expanded <- windows(complete,"k6")
key <- c("lib","chrom","mb")
ids <- read.delim("67_snp_blocks/tables/libraries.tsv")
counts <- c("n","nalt","nn","a","nq")

# 67p13.1  Look at the observation that changed at Mb 61
# All three tables represent the same 62 libraries. A missing row has
# no recorded positive depth. A nonzero row can still fall below 20.
# Each k6 pass uses the same threshold on the adjusted ALT fraction.
example <- "ATACmut1"
trace <- bind_rows(shared11=shared,earlier=restricted,later=expanded,.id="version") %>%
  filter(lib==example,chrom=="chr8",mb %in% c(49,57,61,69)) %>%
  select(version,lib,mb,nalt,n,a,nn,nq,alt_frac,r,call)
print(trace)
write_precise(trace,file.path(out,"atac_marker_example.tsv"))

# 67p13.2  Which recorded depths are shared with each rule?
# Comparing the five summed fields can identify equal totals. It cannot
# recover the individual SNPs that produced those sums. Keep a row for
# every assayed library and interval, including all three missing cases.
ranges <- bind_rows(data.frame(chrom="chr8",mb=28:74),data.frame(chrom="chr14",mb=28:34))
universe <- merge(ranges,data.frame(lib=ids$lib),by=NULL)
extract <- function(d,label) {
  fields <- c(key,counts,"call","r")
  x <- d[fields]
  names(x)[-(1:3)] <- paste(label,names(x)[-(1:3)],sep="_")
  x
}
calls <- universe %>%
  left_join(extract(shared,"shared"),by=key,relationship="one-to-one") %>%
  left_join(extract(restricted,"early"),by=key,relationship="one-to-one") %>%
  left_join(extract(expanded,"later"),by=key,relationship="one-to-one")
stopifnot(sum(!is.na(calls$early_n))==nrow(restricted),sum(!is.na(calls$later_n))==nrow(expanded),
          sum(!is.na(calls$shared_n))==nrow(shared),all(restricted$n>0))
same_sums <- function(first,second) {
  a <- as.matrix(calls[paste(first,counts,sep="_")])
  b <- as.matrix(calls[paste(second,counts,sep="_")])
  rowSums((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a==b))==ncol(a)
}
calls$same_shared <- same_sums("early","shared")
calls$same_expanded <- same_sums("early","later")
calls$changed_call <- with(calls,!is.na(early_call) & !is.na(later_call) & early_call!=later_call)
calls$newly_covered <- with(calls,is.na(early_n) & !is.na(later_n))
calls$newly_measured <- with(calls,!early_call %in% c("B6","carrier","ambiguous") &
                               later_call %in% c("B6","carrier","ambiguous"))
profile <- calls %>% group_by(chrom,mb) %>% summarise(
   shared=sum(!is.na(shared_n)),early=sum(!is.na(early_n)),later=sum(!is.na(later_n)),
   same_shared=all(same_shared),same_expanded=all(same_expanded),
   extra_with_reads=sum(newly_covered),extra_measured=sum(newly_measured),
   changed_among_covered=sum(changed_call),.groups="drop")
print(filter(profile,!same_shared | mb %in% c(57,61)))
print(with(calls,table(early_call,later_call,useNA="always")))
write_precise(profile,file.path(out,"position_support.tsv"))
write_precise(calls,file.path(out,"call_changes.tsv"))

# 67p13.3  A deeper assay can replace a different assay of the same animal
# A missing animal here means no library met the capped-depth criterion.
chosen <- function(folder) {
  d <- read.delim(file.path(folder,"k6/animal_choices.tsv"))
  d %>% filter(chosen) %>% select(mb,animal,genotype,lib,nn,call)
}
animals <- full_join(chosen(early),chosen(complete),by=c("mb","animal","genotype"),
                     suffix=c("_early","_later"),relationship="one-to-one") %>%
  mutate(newly_measured=is.na(lib_early),lost=is.na(lib_later),
         different_assay=!newly_measured & !lost & lib_early!=lib_later,
         changed_call=!newly_measured & !lost & call_early!=call_later)
print(animals %>% filter(mb %in% c(57,61)) %>% group_by(mb,genotype) %>%
        summarise(across(c(newly_measured,lost,different_assay,changed_call),sum),.groups="drop"))
write_precise(animals,file.path(out,"animal_changes.tsv"))

# 67p13.4  Contrast carrier counts and both Fisher tests
# Retain every denominator. The historical comparison to the first
# audit required each of the four table entries to agree within one.
summary_rows <- function(folder) {
  tests <- read.delim(file.path(folder,"k6/chr8_carrier_tables.tsv"))
  threshold <- read.delim(file.path(folder,"confirmation.tsv")) %>%
    filter(version=="k6") %>% select(mb,largest_difference,within_one)
  tests %>% transmute(mb,mutant=mut_carrier,mut_n=mut_carrier+mut_B6+mut_ambig,
                     control=ctrl_carrier,ctrl_n=ctrl_carrier+ctrl_B6+ctrl_ambig,
                     p_as_noncarrier=fisher_p_ambig_as_noncarrier,p_excluded=fisher_p_ambig_dropped) %>%
    left_join(threshold,by="mb",relationship="one-to-one")
}
tests <- full_join(summary_rows(early),summary_rows(complete),by="mb",
                   suffix=c("_early","_later"),relationship="one-to-one")
print(subset(tests,mb %in% c(57,61)))
write_precise(tests,file.path(out,"test_changes.tsv"))

# 67p13.5  Did adding positions matter for the apparent ATAC mixture?
# The pooled comparison is ATACmut1 divided by pooled ATACmut2–6.
# Depth and an undefined denominator matter as much as the ratio.
atac <- function(folder) {
  read.delim(file.path(folder,"k6/atacmut1_core.tsv")) %>%
    select(interval,ATACmut1_reads,ATACmut1,ATACmut2_6_pooled,ratio_mut1_to_mut2_6)
}
paired <- full_join(atac(early),atac(complete),by="interval",
                    suffix=c("_early","_later"),relationship="one-to-one")
print(paired)
write_precise(paired,file.path(out,"atac_changes.tsv"))
cat("Saved regional counts and version-specific calls in",out,"\n")
