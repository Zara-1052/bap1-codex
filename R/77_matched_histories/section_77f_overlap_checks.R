# 77_matched_histories/section_77f_overlap_checks.R
# Do separately constructed estimates agree when they ask exactly the same question?
# Unit: a shared history contrast, retained region estimate or plotted point.
# Inputs: the saved results from 69h, 74e, 75c, 76c–e and g, 77b and d.
# Outputs: 77_matched_histories/tables/{joint_check,quality_check,figure_check}.tsv
# and control_orientation.tsv
# Working directory: research/R
# Rscript 77_matched_histories/section_77f_overlap_checks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
data.table::setDTthreads(1L)
out <- "77_matched_histories/tables"
technical <- "76_tet_controls/tables"
read_table <- function(file) data.table::fread(file,na.strings="NA",data.table=FALSE)

# 1. A PC-only comparison can use bins unsupported in the laboratory.
# The historical cross-check found that adding the lab requirement
# left these estimates unchanged. Check the strata and estimates.
pc <- read_table(file.path(out,"history_balance.tsv.gz")) %>%
       filter(term=="difference",correction=="none",window=="spatial") %>%
       mutate(source=paste0("pc_vs_",control))
lab <- read_table(file.path(out,"history_primary_effects.tsv"))
shared <- inner_join(pc,lab,by=c("mode","late","other","source","mark"),
      relationship="one-to-one",suffix=c("_pc","_joint")) %>%
      mutate(error=abs(value-difference))
print(summarise(shared,shared=n(),max_error=max(error),different_strata=sum(strata_pc!=strata_joint)))
write_precise(shared,file.path(out,"joint_check.tsv"))
stopifnot(nrow(shared)==432L,max(shared$error)<1e-9)

# 2. Restrict the late-read check to original Q20 support. The
# same raw signed fractions should then reproduce the region means
# in 75c, without any stratification or calibration.
quality <- read_table(file.path(technical,"quality_support.tsv.gz")) %>%
   filter(weight=="region",selection=="retained",signal %in% c("q20_h","q20_m","q20_s")) %>%
   mutate(term=sub("^q20_","raw_",signal))
same <- read_table("75_shared_regions/tables/same_regions.tsv.gz") %>%
   filter(control=="both") %>% mutate(window=if_else(window=="gene","body",window),
                                     support=if_else(support=="matched6","six",support))
match <- inner_join(quality,same,by=c("mode","support","group","window","term"),
          suffix=c("_rescan","_first"),relationship="one-to-one") %>%
          mutate(error=abs(estimate_rescan-estimate_first))
print(summarise(match,shared=n(),max_error=max(error),different_counts=sum(regions!=n_first)))
write_precise(match,file.path(out,"quality_check.tsv"))
stopifnot(nrow(match)>100L,max(match$error)<1e-6,all(match$regions==match$n_first))

# 3. The control labeled 5hmC should retain C in BS and mostly
# convert to T in OxBS. Sum the number of sequenced spots once,
# using just R1, before comparing the two chemical channels.
support <- read_table("69_strand_index/whole/full_support.tsv")
spots <- sum(support$spots[support$mate==1])
orientation <- read_table(file.path(technical,"spike_rates.tsv")) %>%
         filter(key=="all",state=="5hmC")
print(orientation)
cat(sprintf("%.0f paired spots across six runs\n",spots))
write_precise(orientation,file.path(out,"control_orientation.tsv"))
stopifnot(spots==1013558894,nrow(orientation)==6L,
          min(orientation$rate[orientation$assay=="BS"])>.85,
          max(orientation$rate[orientation$assay=="Ox"])<.15)
again <- read_table("74_tet_reads/tables/direct_checks.tsv")
stopifnot(nrow(again)==24L,max(again$error)<1e-6)
cat("Largest error in 24 direct recounts",max(again$error),"points\n")

# 4. Every number entering the technical figure must be traceable
# to a single complete estimate with its own two denominators.
display <- read_table(file.path(technical,"technical_plot.tsv"))
comparison <- read_table(file.path(technical,"technical.tsv.gz"))
keys <- c("control","mode","support","layer","weight","group","window","signal")
figure <- left_join(display,comparison,by=keys,relationship="one-to-one",
                    suffix=c("_shown","_computed"))
for (field in c("estimate","lo","hi","n","regions")) {
  error <- abs(figure[[paste0(field,"_shown")]]-figure[[paste0(field,"_computed")]])
  if (anyNA(error) || any(error>1e-9)) stop("Inconsistent figure column ",field)
}
stopifnot(nrow(figure)==20L)
write_precise(figure,file.path(out,"figure_check.tsv"))
cat(nrow(figure),"technical panels checked. Saved the overlapping estimates in",out,"\n")
