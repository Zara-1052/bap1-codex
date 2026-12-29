# 18_local_rna/section_18g_summit_detection.R
# How often is any RNA detectable, and which summits show a directional increase?
# Unit    Raw occurrence and normalized effect per site, then frequency in each DNA group
# Inputs  18b,e DNA membership, oriented counts, library factors and context
# Outputs 18_local_rna/tables/per_site.tsv.gz and detection.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18g_summit_detection.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/summit_groups.R")
out <- "18_local_rna/tables"
sites <- readRDS(file.path(out,"summit_sites.rds"))
values <- readRDS(file.path(out,"summit_rna.rds"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites)
sf <- meta$size_factor
strands <- c(total = "total_core",plus = "plus_core",minus = "minus_core",left_minus = "minus_left",
             right_plus = "plus_right",core_distinct = "total_core_distinct",antisense = "antisense")
base_columns <- c("total_core_base","total_flank_base","out_base","in_base","plus_left_base","plus_right_base",
                  "minus_left_base","minus_right_base","sense_base","antisense_base")

# 18g.1  Count libraries independently of their depth normalization
# A single large library can dominate a pooled count. Retain the number
# of libraries and both extremes. A site without host orientation cannot
# meet a strand-specific detection threshold.
per_site <- sites
for (condition in c("ctrl","mut")) {
  cols <- if (condition == "ctrl") ctrl_col else mut_col
  for (name in names(strands)) {
    prefix <- paste(condition,name,sep = "_")
    n <- values[[strands[[name]]]][,cols]
    per_site[[paste0(prefix,"_raw")]] <- rowSums(n)
    per_site[[paste0(prefix,"_nlibs")]] <- rowSums(n > 0,na.rm = TRUE)
    per_site[[paste0(prefix,"_min")]] <- do.call(pmin,as.data.frame(n))
    per_site[[paste0(prefix,"_max")]] <- do.call(pmax,as.data.frame(n))
    per_site[[paste0(prefix,"_mean")]] <- rowMeans(scaled(n,sf[cols]))
  }
  for (key in base_columns) {
    per_site[[paste(condition,key,sep = "_")]] <- rowMeans(scaled(values[[key]][,cols],sf[cols]))
  }
}

# 18g.2  Separate total abundance, local enrichment and strand-specific steps
# For a plus transcript starting here, mutant signal to the right should
# increase more than signal to the left. Reverse this for minus transcripts.
x <- scaled(values$total_core,sf)
per_site <- per_site %>%
  mutate(effect_count = mut_total_mean-ctrl_total_mean,
         effect_log = log2(.5+mut_total_mean)-log2(.5+ctrl_total_mean),
         strict_up = do.call(pmin,as.data.frame(x[,mut_col])) > do.call(pmax,as.data.frame(x[,ctrl_col])),
         strict_down = do.call(pmax,as.data.frame(x[,mut_col])) < do.call(pmin,as.data.frame(x[,ctrl_col])),
         paired_up = rowSums(x[,mut_col] > x[,ctrl_col]),
         effect_focal = (mut_total_core_base-ctrl_total_core_base)-(mut_total_flank_base-ctrl_total_flank_base),
         effect_outward = (mut_out_base-ctrl_out_base)-(mut_in_base-ctrl_in_base),
         effect_minus_step = (mut_minus_left_base-ctrl_minus_left_base)-(mut_minus_right_base-ctrl_minus_right_base),
         effect_plus_step = (mut_plus_right_base-ctrl_plus_right_base)-(mut_plus_left_base-ctrl_plus_left_base))

# 18g.3  Keep each step of the exploratory bidirectional rule
# Five raw fragments across at least three libraries define repeat detection.
# These are screening rules. No individual-site significance test is implied.
repeated <- function(name) per_site[[paste0(name,"_raw")]] >= 5 & per_site[[paste0(name,"_nlibs")]] >= 3
left <- with(per_site,mut_left_minus_mean >= 1.5*ctrl_left_minus_mean)
right <- with(per_site,mut_right_plus_mean >= 1.5*ctrl_right_plus_mean)
per_site <- per_site %>%
  mutate(detected_both_mut = repeated("mut_plus") & repeated("mut_minus"),
         outward_both_mut = repeated("mut_left_minus") & repeated("mut_right_plus"),
         outward_both_ctrl = repeated("ctrl_left_minus") & repeated("ctrl_right_plus"),
         two_outward_increase = outward_both_mut & left & right & mut_left_minus_mean > ctrl_left_minus_mean &
                                mut_right_plus_mean > ctrl_right_plus_mean,
         two_outward_step_increase = two_outward_increase & effect_minus_step > 0 & effect_plus_step > 0,
         candidate_both_focal = two_outward_step_increase & effect_focal > 0,
         single_focal = effect_focal > 0 & ((repeated("mut_right_plus") & right & effect_plus_step > 0) |
                        (repeated("mut_left_minus") & left & effect_minus_step > 0)),
         observed_both_any = ctrl_total_raw > 0 & mut_total_raw > 0,
         mut_only = ctrl_total_raw == 0 & mut_total_raw > 0,
         mut_only_repeated = ctrl_total_raw == 0 & repeated("mut_total"),
         ctrl_only = ctrl_total_raw > 0 & mut_total_raw == 0,
         zero_both = ctrl_total_raw == 0 & mut_total_raw == 0)
print(per_site %>% filter(site_id %in% c("r361","r744","r30")) %>%
       select(site_id,nearest_name,ctrl_total_raw,mut_total_raw,effect_focal,effect_plus_step,effect_minus_step,single_focal))

# 18g.4  Retain the denominator for every overlapping control assignment
criteria <- c("strict_up","strict_down","detected_both_mut","outward_both_mut","outward_both_ctrl",
              "two_outward_increase","two_outward_step_increase","candidate_both_focal","single_focal",
              "observed_both_any","mut_only","mut_only_repeated","ctrl_only","zero_both")
prefix <- as.vector(outer(c("ctrl","mut"),names(strands),paste,sep = "_"))
results <- list()
for (d in split(groups,list(groups$early,groups$late,groups$group),drop = TRUE)) {
  masks <- summit_subsets(d)
  for (subset in names(masks)) {
    z <- per_site[d$index[masks[[subset]]], ]
    if (!nrow(z)) next
    n <- as.data.frame(as.list(setNames(colSums(z[criteria]),paste0("n_",criteria))))
    results[[length(results)+1L]] <- data.frame(early = d$early[1],late = d$late[1],group = d$group[1],subset,
       n_sites = nrow(z),detected(z,prefix,"_nlibs"),n,n_positive = sum(z$effect_count > 0),
       n_focal_positive = sum(z$effect_focal > 0),n_paired_up_all = sum(z$paired_up == 7),
       median_ctrl_norm = median(z$ctrl_total_mean),median_mut_norm = median(z$mut_total_mean),
       median_effect = median(z$effect_count))
  }
}
detection <- bind_rows(results)
print(detection %>% filter(early == 1,late == 1,group == "R_gain") %>%
        select(subset,n_sites,n_ctrl_total_5in3,n_mut_total_5in3,n_zero_both,n_single_focal,n_candidate_both_focal))
readr::write_tsv(per_site,file.path(out,"per_site.tsv.gz"),num_threads = 1)
readr::write_tsv(detection,file.path(out,"detection.tsv"),num_threads = 1)
cat("Saved",nrow(per_site),"sites and",nrow(detection),"detection summaries to",out,"\n")
