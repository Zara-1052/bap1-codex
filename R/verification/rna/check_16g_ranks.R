# From research/R in mariner_env run   Rscript verification/rna/check_16g_ranks.R
# Use round-trip parsing here to isolate ties from low-level file arithmetic.
suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
pd <- reticulate::import("pandas",convert = FALSE)
read_export <- function(path) reticulate::py_to_r(pd$read_table(path,float_precision = "round_trip"))
file <- "m11_transcript_coverage_effects.tsv.gz"
prior <- read_export(file.path("../investigations/perturbation_rna/results",file))
imported <- read_export(file.path("16_external_rna/tables",file))
full <- read_export("16_external_rna/tables/m11_transcript_coverage_effects_full_precision.tsv.gz")
keys <- c("tx","panel","prior","feature","threshold")
stopifnot(all(vapply(keys,function(k) all(prior[[k]] == imported[[k]] & prior[[k]] == full[[k]]),logical(1))))
ranked <- data.frame(prior[keys],previous = prior$predicted,imported = imported$predicted,full = full$predicted) %>%
  group_by(panel,prior,feature,threshold) %>%
  mutate(previous_rank = rank(previous),imported_rank = rank(imported),full_rank = rank(full)) %>% ungroup()
changed <- filter(ranked,previous_rank != imported_rank | previous_rank != full_rank)
readr::write_tsv(changed,"verification/rna/16g_rank_changes.tsv")
cat(nrow(changed),"changed ranks,",n_distinct(changed$tx),"transcripts,",
    sum(sign(ranked$previous) != sign(ranked$full)),"sign changes\n")
print(head(changed))
stopifnot(all(ranked$previous_rank == ranked$imported_rank))
