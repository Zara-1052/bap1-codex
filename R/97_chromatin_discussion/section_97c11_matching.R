# 97_chromatin_discussion/section_97c11_matching.R
# Does the extra adult H3K27me3 at H2AK119ub gains survive balancing active chromatin?
# Unit    A 50 bp bin of active territory within a segment and one adult library pair.
# Inputs  23a–d segment profiles, coarsened matching weights, converse tests, and 23co workbook versions.
# Outputs 97_chromatin_discussion/tables/matching_{pairs,summary,converse,slopes}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c11_matching.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

old <- "23_active_domains/tables"
updated <- "23_peak_coordinates/tables/23_active_domains"
locations <- c(reported=file.path(old,"historical"),full_pairs=old,workbook=updated)
libraries <- read.delim(file.path(old,"library_counts.tsv"))
me3 <- filter(libraries,assay=="H3K27me3",stage=="adult")
print(me3[,c("pair_id","date","genotype","library","readable_total")])

# 1. Start with one of four numbered comparisons across three
# dates. 'Active' is outside control H3K27me3 and inside a control
# H3K27ac, H3K4me3 or ATAC peak. The comparator has no tested
# H2AK119ub peak. A tested, unchanged peak is a separate category.
read_segments <- function(folder,pair) {
  as.data.frame(readRDS(file.path(folder,"profiles",paste0("pair",pair,".rds"))))
}
log_share_change <- function(segments,multiplier=1) {
  mutant <- sum(segments$mut*multiplier)/unique(segments$depth_mut)
  control <- sum(segments$ctrl*multiplier)/unique(segments$depth_ctrl)
  stopifnot(length(mutant)==1L,length(control)==1L,mutant>0,control>0)
  log2(mutant/control)
}
segments <- read_segments(old,1)
gained <- subset(segments,ovl==1)
outside <- subset(segments,ovl==0)
cat("First excess before matching",log_share_change(gained)-log_share_change(outside),"\n")

# 2. 23b formed thirds of gain territory on each of five measurements
# (width, control ac, ac change, control ub and adult control me3 on
# other dates). A stratum must contain both groups. Keep every gain
# bin in supported strata. In the comparator, multiply counts by
# gain area divided by comparator area within the stratum.
matched_pair <- function(version,pair) {
  folder <- if (version=="workbook") updated else old
  x <- read_segments(folder,pair)
  focal <- subset(x,ovl==1)
  comparator <- subset(x,ovl==0)
  plans <- readRDS(file.path(locations[[version]],"weights",paste0(pair,"_active_none_cem3.rds")))
  weights <- as.data.frame(plans$comparison)
  stopifnot(!anyDuplicated(focal$seg),!anyDuplicated(plans$focal),
            !anyDuplicated(weights$seg),identical(comparator$seg,weights$seg),
            identical(comparator$n_bins,weights$bins))
  included <- filter(focal,seg %in% plans$focal)
  excluded <- filter(focal,!seg %in% plans$focal)
  stopifnot(nrow(included)==length(plans$focal),
            abs(sum(included$n_bins)-sum(weights$territory_mass))<1e-7)
  a <- log_share_change(focal)
  b <- log_share_change(comparator)
  a1 <- log_share_change(included)
  b1 <- log_share_change(comparator,weights$multiplier)
  date <- unique(me3$date[me3$pair_id==pair])
  data.frame(version,pair,date,n_treated=nrow(focal),n_comp=nrow(comparator),gain_bins=sum(focal$n_bins),
     retained_segments=nrow(included),retained_bins=sum(included$n_bins),
     excluded_bins=sum(excluded$n_bins),treated_territory_kept=sum(included$n_bins)/sum(focal$n_bins),
     E_treated=a,E_comp_raw=b,excess_raw=a-b,E_treated_kept=a1,E_comp_adj=b1,excess_adj=a1-b1)
}
pair_ids <- sort(unique(me3$pair_id))
per_pair <- bind_rows(lapply(names(locations),function(tag) {
  bind_rows(lapply(pair_ids,function(id) matched_pair(tag,id)))
}))
print(filter(per_pair,version=="reported"))
write_precise(per_pair,file.path(out,"matching_pairs.tsv"))

# 3. Average the four excesses, weighting pairs equally. The
# unmatched comparison uses the whole gain area. Retention averages
# the pair-specific percentages of bins. Also count the segments.
summary <- per_pair %>% group_by(version) %>%
  summarise(pairs=n(),dates=n_distinct(date),gain=mean(E_treated),outside=mean(E_comp_raw),
    before=mean(excess_raw),raw_area_percent=100*mean((retained_bins+excluded_bins)/gain_bins),before_positive=sum(excess_raw>0),
    after=mean(excess_adj),matched_area_percent=100*mean(treated_territory_kept),
    after_positive=sum(excess_adj>0),retained_segments_percent=100*mean(retained_segments/n_treated),
    .groups="drop")
print(as.data.frame(summary))
write_precise(summary,file.path(out,"matching_summary.tsv"))

# 4. Reverse the comparison. At similar ub change, compare ac losses
# of at least 0.5 log2 against stable ac (within 0.2 log2 of zero).
# The joint binomial slopes from 23d condition on both changes. They
# describe relative counts and cannot measure enzyme recruitment.
read_fit <- function(tag,key) read.delim(file.path(locations[[tag]],paste0(key,".tsv")))
converse <- bind_rows(lapply(names(locations),function(tag) {
  read_fit(tag,"converse_balance") %>% filter(group=="all_active") %>%
    select(pair,n_treated,n_comp,excess_adj,ub_change_treated,ub_change_comp_adj,
           ac_change_treated,ac_change_comp_adj) %>% mutate(version=tag)
}))
slopes <- bind_rows(lapply(names(locations),function(tag) {
  read_fit(tag,"glm_coefficients") %>% filter(model=="c_ubchange+acchange+cov",
      term %in% c("ac_change","ub_change")) %>% mutate(version=tag)
}))
print(converse %>% group_by(version) %>% summarise(effect=mean(excess_adj),
   positive=sum(excess_adj>0),ub_gap=max(abs(ub_change_treated-ub_change_comp_adj))))
print(slopes %>% group_by(version,term) %>% summarise(per_log2=mean(coef_log2_per_unit),
   per_sd=mean(coef_log2_per_sd),.groups="drop"))
write_precise(converse,file.path(out,"matching_converse.tsv"))
write_precise(slopes,file.path(out,"matching_slopes.tsv"))
cat("Saved pair comparisons, matching and joint slopes in",out,"\n")
