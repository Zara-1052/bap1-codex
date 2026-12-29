# 65_methylation_panels/section_65p08c_chromosome_contrasts.R
# How variable is active minus repressed across the sampled genome?
# Unit    An autosome, resampled with all its genes or all its promoters.
# Inputs  65p04 state annotations and 65p06 sampled chromosome labels.
# Outputs 65_methylation_panels/tables/state_contrasts.tsv and state_draws.rds.
# From research/R run
# Rscript 65_methylation_panels/section_65p08c_chromosome_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/state_tables.R")
source("65_methylation_panels/autosome_resampling.R")
calls <- read_panel_file("dmr_states.rds")
draws <- read_panel_file("gene_bootstrap.rds")$draws
labels <- c(gene="gene body",prom="promoter 1kb")
contrasts <- c("mean diff Active - Repressed (pp)",
     "sig-up rate Active - Repressed (pct points of tested)",
     "sig-down rate Active - Repressed (pct points of tested)")

# 1. Compute the three contrasts separately for each modification.
# Each selected chromosome contributes both states, keeping the
# covariance within that chromosome in every resample.
state_gap <- function(unit,mark) {
  d <- state_population(calls,unit,mark)
  d <- d[d$chr %in% mouse_autosomes & d$chromatin_state %in% state_order[1:2],]
  stopifnot(identical(d$state_bed,d$chromatin_state))
  active <- d$chromatin_state==state_order[1]
  values <- with(d,cbind(100*mod_difference,100*(significant & mod_difference>0),
                         100*(significant & mod_difference<0)))
  colnames(values) <- c("mean","gain","loss")
  observed <- colMeans(values[active,])-colMeans(values[!active,])
  active_draw <- resampled_means(values[active,],d$chr[active],draws)
  repressed_draw <- resampled_means(values[!active,],d$chr[!active],draws)
  gaps <- active_draw-repressed_draw
  limits <- apply(gaps,2,percentiles)
  summary <- data.frame(unit=labels[[unit]],mark=mark_name[[mark]],contrast=contrasts,
      n_active=sum(active),n_repressed=sum(!active),estimate=observed,
      chrom_boot_lo=limits[1,],chrom_boot_hi=limits[2,],n_boot=colSums(is.finite(gaps)))
  list(summary=summary,values=gaps)
}

# 2. An interval excluding zero describes genomic variation conditional
# on these pools and the fitted calls. Per-pool agreement follows in 65p09.
gene_mc <- state_gap("gene","mc")
print(gene_mc$summary)
comparisons <- list(gene_mc=gene_mc,gene_hmc=state_gap("gene","hmc"),
                    prom_mc=state_gap("prom","mc"),prom_hmc=state_gap("prom","hmc"))
result <- bind_rows(lapply(comparisons,function(x) x$summary))
print(result)
write_precise(result,file.path(panel_dir,"state_contrasts.tsv"))
saveRDS(lapply(comparisons,function(x) x$values),file.path(panel_dir,"state_draws.rds"))
cat("Saved twelve contrasts with",nrow(draws$index),"joint resamples each in",panel_dir,"\n")
