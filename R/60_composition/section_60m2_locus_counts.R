# 60_composition/section_60m2_locus_counts.R
# How many ATAC peaks contribute a center and flanks in each shared-site contrast?
# Unit    One eligible adult ATAC peak before requiring reference coverage
# Inputs  60d,g common positions, 60l shared masks, 60m contrasts
# Outputs 60_composition/tables/{paired_reference_loci.tsv.gz,shared_count_summary.tsv}
# From research/R in mariner_env run   Rscript 60_composition/section_60m2_locus_counts.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/mixture_inputs.R")
out <- "60_composition/tables"
ref <- load_grid()
targets <- readRDS(file.path(out,"target_windows.rds"))$assays
ranges <- read.delim(file.path(out,"contrast_ranges_sum.tsv"))

# 60m2.1  Recount the genomic pairs before using any reported denominator
# An observed core alone cannot contribute to a core-versus-flank test.
# This distinction matters when all nine reference classes must have data.
records <- list()
for (support in c("calibrated","raw","six","nine","all12")) {
  selected <- if (support %in% names(shared_sets)) {
    readRDS(file.path("60_composition/shared",paste0(support,".rds")))$shared
  } else rep(TRUE,length(ref))
  for (direction in c("loss","gain")) {
    d <- targets[[paste0("atac_",direction)]]
    regions <- focal_positions(ref,d)
    center <- restrict_positions(regions$core,selected)$n
    flanks <- restrict_positions(regions$flank,selected)$n
    records[[length(records)+1L]] <- data.frame(support,direction,chrom = d$chrom,center = d$center,
      n_core = center,n_flank = flanks,eligible = center > 0L & flanks > 0L)
  }
}
loci <- bind_rows(records)
print(with(filter(loci,support == "nine",direction == "loss"),table(core = n_core > 0,flanks = n_flank > 0)))
stopifnot(!anyDuplicated(loci[c("support","direction","chrom","center")]))

# 60m2.2  Pair the exact locus counts with the corresponding estimated effects
counts <- loci %>% group_by(support) %>%
  summarise(loss = sum(eligible & direction == "loss"),gain = sum(eligible & direction == "gain"),.groups = "drop")
centers <- ranges %>% filter(contrast == "center_contrast") %>% select(support,center_pp = delta,center_lo = lo,center_hi = hi)
flanks <- ranges %>% filter(contrast == "flank_contrast") %>% select(support,flank_pp = delta,flank_lo = lo,flank_hi = hi,
                                                                   reference_range_pp = range_pp)
summary <- counts %>% left_join(centers,by = "support",relationship = "one-to-one") %>%
  left_join(flanks,by = "support",relationship = "one-to-one") %>% arrange(match(support,unique(loci$support)))
print(summary)
readr::write_tsv(loci,file.path(out,"paired_reference_loci.tsv.gz"),num_threads = 1)
readr::write_tsv(summary,file.path(out,"shared_count_summary.tsv"),num_threads = 1)
cat("Saved the paired locus decisions and unrounded DNA contrasts to",out,"\n")
