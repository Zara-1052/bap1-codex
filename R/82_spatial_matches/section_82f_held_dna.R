# 82_spatial_matches/section_82f_held_dna.R
# What happens to modified CG, the 5hmCG share and protected CAC at the same matched peaks?
# Unit: one held-out DNA pool contrast in one genomic band and response group.
# Inputs: 81d DNA profiles, 82d matching weights and 82e transferred weights.
# Outputs: 82_spatial_matches/tables/{assigned_profiles.rds,example_assignments.tsv}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82f_held_dna.R

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
})
source("82_spatial_matches/matched_dna.R")
panel <- read_panel_map()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
earlier <- readRDS(file.path(match_tables,"earlier_weights.rds"))
models <- read.delim(file.path(match_fits,"models.tsv"))

# 1. Follow one real female pair in the core of the first assignment.
# Fold 0 uses the first controls to calibrate and leaves suffix 2 for
# testing. First average M and H over sites, then form H/(H+M).
w <- readRDS(balance_file("w","main","group"))
test <- filter(w,model=="control",fold==0L,rot==0L)
blocks <- block_weights(test,panel)
dna <- panel_dna("core")
columns <- c("M9","M13","H9","H13","T9","T13","CAC_ctrl","CAC_mut")
observed <- assigned_means(blocks,dna[columns])
one <- data.frame(blocks$keys,observed[,"full", ])
one <- one %>% mutate(adult_T=T13-T9,adult_H=H13-H9,
             adult_share=100*H13/(H13+M13)-100*H9/(H9+M9),CAC=CAC_mut-CAC_ctrl)
print(select(one,group,T9,H9,adult_T,adult_H,adult_share,CAC))
write_precise(one,file.path(match_tables,"example_assignments.tsv"))

# 2. In the new comparison each test half contains two sexes.
# The older comparison has one sex and two potentially different
# suffixes for the two ages. Inspect which slots are actually used.
print(keep_pairs(blocks$keys,"adult",FALSE))
design <- distinct(earlier,rot,fold)
print(data.frame(design,early=keep_pairs(design,"P12",TRUE),adult=keep_pairs(design,"adult",TRUE)))

# 3. Omit one chromosome at a time, preserving the same date rotation
# and peak weights throughout. Full-interval eligibility supports only
# the full interval. Other selections require all five bands.
analyze <- function(i) {
  job <- models[i, ]
  z <- if (job$mask=="full") "full" else main_bands
  selected <- readRDS(balance_file("w",job$mask,job$spec))
  tested <- measure_panel(panel,selected,FALSE,z)
  cat(job$mask,job$spec,nrow(tested),"pool and omission rows\n")
  tested
}
parts <- parallel::mclapply(seq_len(nrow(models)),analyze,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
previous <- measure_panel(panel,earlier,TRUE,main_bands)
combined <- bind_rows(bind_rows(parts),previous)
stopifnot(!anyDuplicated(combined[c(model_keys,"group","zone","metric","omit")]))
print(filter(combined,mask=="main",model=="control",spec=="group",zone=="core",
             omit==0L,metric=="adult_T"))
saveRDS(combined,file.path(match_tables,"assigned_profiles.rds"))
cat(nrow(combined),"assigned profile estimates in",match_tables,"\n")
