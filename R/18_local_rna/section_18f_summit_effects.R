# 18_local_rna/section_18f_summit_effects.R
# Does local RNA rise, and is the change greater at a summit than in its flanks?
# Unit    One group mean per adult library, seven matched mutant minus control differences
# Inputs  18b,e DNA memberships, oriented RNA counts and library factors
# Outputs 18_local_rna/tables/effects.tsv.gz, libraries.tsv.gz, summit_norm_sensitivity.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18f_summit_effects.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/summit_groups.R")
out <- "18_local_rna/tables"
sites <- readRDS(file.path(out,"summit_sites.rds"))
values <- readRDS(file.path(out,"summit_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites)
stopifnot(identical(colnames(values$total_core),meta$public_name))
scales <- c("size_factor","depth_factor","mapped_factor")

# 18f.1  Start with the first control assignment and distal RING1B gains
# Count every position, including zeros. Average fragments across summits
# before taking the log. For the focal contrast, divide core depth by
# flanking depth separately in each library, then compare log2 ratios.
primary <- groups %>% filter(early == 1,late == 1,group == "R_gain",distal)
core <- scaled(values$total_core[primary$index, ],meta$size_factor)
center <- scaled(values$total_core_base[primary$index, ],meta$size_factor)
flank <- scaled(values$total_flank_base[primary$index, ],meta$size_factor)
paired <- data.frame(pair = 1:7,
   change = log2(colMeans(core)[mut_col])-log2(colMeans(core)[ctrl_col]),
   focal = log2(colMeans(center)/colMeans(flank))[mut_col]-log2(colMeans(center)/colMeans(flank))[ctrl_col])
print(paired)
cat("Average log2 fragment change",mean(paired$change),"and focal change",mean(paired$focal),"\n")
check <- summit_means(values,primary$index,meta$size_factor)
stopifnot(max(abs(check["total_core_logmean", ]-log2(colMeans(core)))) < 1e-12)

# 18f.2  Compare against the early-only peaks below the RING1B gain cutoff
# The group difference is computed in each library before differencing
# pairs. The t intervals describe library variability at fixed positions.
effects <- libraries <- normalized <- list()
assignments <- split(groups,list(groups$early,groups$late),drop = TRUE)
for (d in assignments) {
  early <- d$early[1]
  late <- d$late[1]
  masks <- summit_subsets(d)
  for (subset in names(masks)) {
    idx <- lapply(c("R_gain","R_below"),function(group) d$index[masks[[subset]] & d$group == group])
    names(idx) <- c("R_gain","R_below")
    for (scale in scales) {
      means <- list()
      for (group in names(idx)) {
        i <- idx[[group]]
        if (!length(i)) next
        means[[group]] <- summit_means(values,i,meta[[scale]])
        header <- data.frame(n_sites = length(i),n_chr = n_distinct(sites$chrom[i]),ess = length(i),
                             normalization = scale,early,late,group,subset)
        effects[[length(effects)+1L]] <- data.frame(header,paired_effects(means[[group]]))
        libraries[[length(libraries)+1L]] <- data.frame(header,library_values(means[[group]],meta$public_name))
      }
      if (length(means) == 2L) {
        contrast <- means$R_gain-means$R_below
        effects[[length(effects)+1L]] <- data.frame(n_sites = length(idx$R_gain),n_comparator = length(idx$R_below),
          n_chr = n_distinct(sites$chrom[idx$R_gain]),normalization = scale,early,late,
          group = "gain_minus_below",subset,paired_effects(contrast))
      }
    }
  }

  # 18f.3  Include unique autosomal fragment depth as a fourth scale
  # In this sensitivity the label distal_intergenic refers to the wider
  # ±2 kb gene exclusion. The primary summary calls it distal_intergenic_2kb.
  for (group in c("R_gain","R_below")) {
    for (subset in c("all","distal","distal_intergenic")) {
      mask <- if (subset == "distal_intergenic") masks$distal_intergenic_2kb else masks[[subset]]
      i <- d$index[mask & d$group == group]
      for (scale in c(scales,"unique_factor")) {
        x <- scaled(values$total_core[i, ,drop = FALSE],meta[[scale]])
        summaries <- rbind(mean = colMeans(x),log_of_mean = log2(colMeans(x)),mean_log1p = colMeans(log2(1+x)))
        normalized[[length(normalized)+1L]] <- data.frame(early,late,group,subset,n = length(i),
                                                    normalization = scale,paired_effects(summaries))
      }
    }
  }
}
effects <- bind_rows(effects)
libraries <- bind_rows(libraries)
normalized <- bind_rows(normalized)
print(filter(effects,early == 1,late == 1,subset == "distal",normalization == "size_factor",
             metric %in% c("total_core","total_core_logmean","focal_log","outward_log","outward_diff")))
readr::write_tsv(effects,file.path(out,"effects.tsv.gz"),num_threads = 1)
readr::write_tsv(libraries,file.path(out,"libraries.tsv.gz"),num_threads = 1)
readr::write_tsv(normalized,file.path(out,"summit_norm_sensitivity.tsv"),num_threads = 1)
cat("Saved",nrow(effects),"summaries and",nrow(libraries),"library means to",out,"\n")
