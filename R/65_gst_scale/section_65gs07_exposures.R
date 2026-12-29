# 65_gst_scale/section_65gs07_exposures.R
# Which per-library offset enters a GST genotype comparison?
# Unit    One alignment library and one source of normalization.
# Inputs  65ga02 library depth, 65ga08 February counts and union assignments,
#         65gs05 factor estimates.
# Outputs 65_gst_scale/tables/ size_factors.tsv, size_factor_offsets.tsv,
#         background_depth.tsv, study_factor_import.tsv and study_exposures.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs07_exposures.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
lib <- read_gst("library_size.tsv")
heights <- read_scale("percentile_factors.tsv")
counts <- gst_counts("feb","q15")
population <- subset(read_gst("interval_totals.tsv"),rule=="q15")
stopifnot(identical(lib$track,heights$track),identical(lib$track,colnames(counts)),
          identical(lib$track,population$track))

# 1. A decimal reader sits between the observed percentile ratios
# and the count models. Round-trip only this column using the
# original parser. Preserve the unrounded values from 65gs05 too.
pd <- reticulate::import("pandas",convert=FALSE)
path <- file.path(scale_tables,"study_factor_import.tsv")
reticulate::r_to_py(heights[c("track","nf_obs")])$to_csv(path,sep="\t",index=FALSE)
input <- reticulate::py_to_r(pd$read_csv(path,sep="\t"))
stopifnot(identical(input$track,lib$track))
cat(sum(input$nf_obs!=heights$nf_obs),"last-bit factor differences after the TSV round trip\n")

# 2. The initial outside count subtracted every assignment.
# A proper pair can hit more than one window. Recompute the
# denominator with distinct molecules, leaving both versions visible.
observed <- colSums(counts)
stopifnot(all(population$summed_overlaps==observed),all(population$fragments==lib$frag_q15))
factors <- data.frame(lib[c("track","stage","batch","genotype","replicate")],
   in_windows_q15=observed,frip_q15=observed/lib$frag_q15,sf_diffbind_full=lib$diffbind_libsize,
   sf_aut_q15=lib$frag_q15,sf_share_q30u=lib$frag_q30u,sf_background=lib$frag_q15-observed,
   sf_percentile=lib$bam_mapped*input$nf_obs,sf_outside=population$outside,
   sf_percentile_full=lib$bam_mapped*heights$nf_obs,row.names=NULL)
background <- data.frame(track=lib$track,original=factors$sf_background,corrected=factors$sf_outside,
       extra=population$repeated,change_log2=log2(factors$sf_outside/factors$sf_background))
stopifnot(all(background$corrected-background$original==background$extra))
print(background)
write_precise(background,file.path(scale_tables,"background_depth.tsv"))
write_precise(factors,file.path(scale_tables,"size_factors.tsv"))
# Serialize in the historical order and format for the R model.
reticulate::r_to_py(factors)$to_csv(file.path(scale_tables,"study_exposures.tsv"),sep="\t",index=FALSE)

# 3. Estimate the change in the mean log2 divisor relative to full
# depth. The normalized signal moves in the opposite direction.
# The FRiP row is the mean log2 assignment fraction difference.
rows <- list()
for (scale in c(grep("^sf_",names(factors),value=TRUE),"frip_q15","frip_distinct")) {
  value <- if (scale=="frip_distinct") log2(population$any_hit/lib$frag_q15) else
       if (scale=="frip_q15") log2(factors$frip_q15) else
         log2(factors[[scale]]/factors$sf_diffbind_full)
  rows[[scale]] <- factors %>% mutate(y=value) %>% group_by(stage,batch) %>%
      summarise(scale=scale,n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
                 mean_log2_mut_minus_ctrl=mean(y[genotype=="mut"])-mean(y[genotype=="ctrl"]),.groups="drop")
}
offsets <- bind_rows(rows)
print(offsets %>% filter(stage=="adult",scale %in% c("sf_background","sf_outside","sf_percentile")))
write_precise(offsets,file.path(scale_tables,"size_factor_offsets.tsv"))
cat("Saved full and reconstructed exposures in",scale_tables,"\n")
