# 18_local_rna/section_18i_summit_balance.R
# Relative to comparable peaks, is there extra RNA at a RING1B gain?
# Unit    A library difference between two weighted summit populations
# Inputs  18b,e,f groups, oriented counts, library factors
# Outputs 18_local_rna/tables/balance_*, balanced_effects.tsv.gz and balanced_pairs.tsv.gz
# From research/R in cleave run   Rscript 18_local_rna/section_18i_summit_balance.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/summit_groups.R")
source("18_local_rna/overlap_weights.R")
out <- "18_local_rna/tables"
sites <- readRDS(file.path(out,"summit_sites.rds"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites)
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
values <- readRDS(file.path(out,"summit_rna.rds"))
sf <- meta$size_factor
contexts <- c("all","distal","distal_intergenic_core","distal_unique_intron")
measurements <- c("total_core","total_core_logmean","total_core_meanlog","total_core_distinct",
  "total_core_distinct_logmean","total_core_base","total_core_base_logmean","total_flank_base",
  "focal_log","focal_diff","outward_log","outward_diff","plus_step_diff","minus_step_diff","antisense","antisense_meanlog")
rna_baseline <- c("total_core","total_flank","total_far","plus_core","minus_core")

# 18i.1  Predict gain status from context and control DNA
# Weight a gain by 1−p and a below-cutoff summit by p. Sites near complete
# separation then have little influence. Inspect the first held-out pair.
summit_design <- function(d) {
  fixed <- d[c("gc","visible_500","e_total_c","a_total_c")]
  for (key in c("cpg","any_tss","exon","all_body","repeats","island")) {
    fixed[[paste0("log_",key)]] <- log1p(d[[key]])
  }
  data.frame(fixed,context_indicators(d$core_stratum))
}
primary <- groups %>% filter(early == 1,late == 1,distal)
fixed <- summit_design(primary)
baseline <- training_rna(values,primary$index,sf,rna_baseline,1L)
features <- fixed
features[paste0("RNA_",rna_baseline)] <- log1p(baseline)
first_fit <- overlap_fit(features,primary$group == "R_gain",max_iter = 1000L)
print(head(data.frame(primary[c("site_id","group")],baseline,weight = first_fit$weight)))
print(balance_statistics(first_fit$standardized,primary$group == "R_gain",first_fit$weight))

# 18i.2  Estimate each pair with both of its libraries held out
# Within a pair, all sites have the same weights for mutant and control.
# For each group retain weighted measurements in the two adjacent columns.
compare_summits <- function(d,subset,design) {
  gain <- d$group == "R_gain"
  fixed <- summit_design(d)
  header <- data.frame(early = d$early[1],late = d$late[1],subset,design)
  gain_values <- below_values <- matrix(NA_real_,length(measurements),14,dimnames = list(measurements,meta$public_name))
  diagnostics <- weights <- pairs <- parameters <- list()
  for (pair in 1:7) {
    features <- fixed
    if (design == "add_control_RNA") {
      baseline <- training_rna(values,d$index,sf,rna_baseline,pair)
      features[paste0("RNA_",rna_baseline)] <- log1p(baseline)
    }
    fit <- overlap_fit(features,gain,max_iter = 1000L)
    w <- fit$weight
    cols <- c(ctrl_col[pair],mut_col[pair])
    means <- function(include) summit_means(values,d$index[include],sf,w[include],cols)[measurements, ]
    gain_values[,cols] <- means(gain)
    below_values[,cols] <- means(!gain)
    weights[[pair]] <- data.frame(header,pair,site_id = d$site_id,weight = w)
    parameters[[pair]] <- data.frame(header,pair,fit_parameters(fit))
    for (group in c("R_gain","R_below")) {
      z <- if (group == "R_gain") gain_values[,cols] else below_values[,cols]
      pairs[[length(pairs)+1L]] <- data.frame(header,pair,group,metric = measurements,
        ctrl = z[,1],mut = z[,2],effect = z[,2]-z[,1],row.names = NULL)
    }
    # Evaluate imbalance in the training design and in the held-out control.
    held <- values$total_core[d$index,cols[1]]/sf[cols[1]]
    balance <- balance_statistics(cbind(fit$standardized,held_ctrl_core_count = held),gain,w)
    diagnostics[[pair]] <- data.frame(header,pair,n_gain = sum(gain),n_below = sum(!gain),
      ess_gain = effective_sites(w[gain]),ess_below = effective_sites(w[!gain]),
      metric = c(paste0("train_",names(features)),"held_ctrl_core_count"),
      standardized_pre = balance$before,standardized_weighted = balance$after)
  }
  # Refitting in overlapping control sets makes these approximate intervals.
  effects <- bind_rows(R_gain = paired_effects(gain_values),R_below = paired_effects(below_values),
                       gain_minus_below = paired_effects(gain_values-below_values),.id = "group")
  list(effects = data.frame(header,n_gain = sum(gain),n_below = sum(!gain),effects),
       pairs = bind_rows(pairs),balance = bind_rows(diagnostics),weights = bind_rows(weights),
       parameters = bind_rows(parameters))
}

# 18i.3  Restrict each DNA assignment and compare both adjustment choices
results <- list()
for (groups_here in split(groups,list(groups$early,groups$late),drop = TRUE)) {
  masks <- summit_subsets(groups_here)
  for (subset in contexts) {
    d <- groups_here[masks[[subset]], ]
    if (min(sum(d$group == "R_gain"),sum(d$group == "R_below")) < 12L) next
    for (design in c("fixed_context","add_control_RNA")) {
      results[[length(results)+1L]] <- compare_summits(d,subset,design)
    }
  }
}
effects <- bind_rows(lapply(results,"[[","effects"))
pairs <- bind_rows(lapply(results,"[[","pairs"))
weights <- bind_rows(lapply(results,"[[","weights"))
balance <- bind_rows(lapply(results,"[[","balance"))
parameters <- bind_rows(lapply(results,"[[","parameters"))
print(filter(effects,early == 1,late == 1,subset == "distal",group == "gain_minus_below",
             metric %in% c("total_core_logmean","focal_log")))
readr::write_tsv(effects,file.path(out,"balanced_effects.tsv.gz"),num_threads = 1)
readr::write_tsv(pairs,file.path(out,"balanced_pairs.tsv.gz"),num_threads = 1)
readr::write_tsv(weights,file.path(out,"balance_weights.tsv.gz"),num_threads = 1)
readr::write_tsv(balance,file.path(out,"balance_diagnostics.tsv.gz"),num_threads = 1)
readr::write_tsv(parameters,file.path(out,"balance_fit.tsv.gz"),num_threads = 1)
cat("Saved",nrow(weights),"weights and",nrow(effects),"paired summaries to",out,"\n")
