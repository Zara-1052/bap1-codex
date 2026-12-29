# 18_local_rna/section_18n_reciprocal_direction.R
# Does the RNA response differ between normal DNA-loss and DNA-gain windows?
# Unit    One loss-minus-gain difference per library, then seven matched pair contrasts
# Inputs  18e sample order and 18k equal-tile library means
# Outputs 18_local_rna/tables/tile_direction_contrasts.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18n_reciprocal_direction.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
out <- "18_local_rna/tables"
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
library_means <- read.delim(file.path(out,"tile_libraries.tsv.gz"),colClasses = c(split = "character"))
metrics <- c("frag_logmean","frag_meanlog","core1000_logmean","focal_log","outward_log","outward_diff",
             "anti_frag_meanlog","host_frag_meanlog")
subsets <- c("all","distal","distal_outside_ring","distal_intergenic_2kb","distal_unique_intron")
flags <- c("both","k4_alone","ring_alone","neither","ac_loss","no_ac_loss")
comparisons <- list(c("both","neither"),c("both","k4_alone"),c("ac_loss","no_ac_loss"))

# 18n.1  Compare directions in the same library
# The first difference removes shared library factors on the log scale.
# The second, mutant minus control, compares the responses across age
# trajectories. No mouse-level correspondence between RNA and DNA is assumed.
wide <- library_means %>% filter(split %in% c("11","22"),subset %in% subsets,metric %in% metrics,flag %in% flags) %>%
  select(split,subset,metric,sample,direction,flag,value) %>%
  tidyr::pivot_wider(names_from = c(direction,flag),values_from = value)
example <- wide %>% filter(split == "11",subset == "distal_outside_ring",metric == "frag_logmean")
example <- example[match(meta$public_name,example$sample), ]
print(example %>% transmute(sample,loss_both,gain_both,difference = loss_both-gain_both))

# 18n.2  Subtract the comparator within each DNA trajectory as a sensitivity
# Keep the original order of arithmetic for inspecting sparse ratios.
summaries <- list()
for (d in split(wide,list(wide$split,wide$subset,wide$metric),drop = TRUE)) {
  stopifnot(nrow(d) == 14L,setequal(d$sample,meta$public_name))
  d <- d[match(meta$public_name,d$sample), ]
  series <- list()
  for (flag in flags) {
    series[[paste0(flag,"_loss_vs_gain")]] <- d[[paste0("loss_",flag)]]-d[[paste0("gain_",flag)]]
  }
  for (pair in comparisons) {
    difference <- function(direction) d[[paste0(direction,"_",pair[1])]]-d[[paste0(direction,"_",pair[2])]]
    name <- paste0(pair[1],"_minus_",pair[2],"_loss_vs_gain")
    series[[name]] <- difference("loss")-difference("gain")
  }
  effect <- paired_effects(do.call(rbind,series)) %>% rename(comparison = metric)
  summaries[[length(summaries)+1L]] <- data.frame(split = d$split[1],subset = d$subset[1],metric = d$metric[1],effect)
}
contrasts <- bind_rows(summaries)
print(filter(contrasts,split == "11",subset == "distal_outside_ring",comparison == "both_loss_vs_gain"))
readr::write_tsv(contrasts,file.path(out,"tile_direction_contrasts.tsv"),num_threads = 1)
cat("Saved",nrow(contrasts),"direction comparisons to",out,"\n")
