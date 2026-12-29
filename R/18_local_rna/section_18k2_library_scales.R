# 18_local_rna/section_18k2_library_scales.R
# Does the comparison depend on library depth, neighboring tiles or a long host gene?
# Unit    Weighted tile, with weights normalized within each genotype comparison
# Inputs  18k main group effects, 18a,j windows and RNA, 18e normalization
# Outputs 18_local_rna/tables/tile_effects.tsv.gz with primary and sensitivity results
# From research/R in cleave run   Rscript 18_local_rna/section_18k2_library_scales.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/tile_groups.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
stopifnot(identical(colnames(values$frag),meta$public_name))

# 18k2.1  Reweight the same groups after setting the eligible positions
# A 25 kb bin, or a host gene under gene_or_bin, has total weight one.
# In a separate sensitivity replace the TE size factor by processed read
# depth or eligible autosomal fragment depth. Cross these two decisions.
alternatives <- expand.grid(split = c("11","22"),direction = c("gain","loss"),
  subset = c("distal","distal_outside_ring","distal_intergenic_2kb","distal_unique_intron"),
  unit = c("tile","neighborhood","gene_or_bin"),normalization = c("size_factor","depth_factor","unique_factor"),
  stringsAsFactors = FALSE)
alternatives <- alternatives %>% filter(unit != "tile" | normalization != "size_factor")
additional <- compare_tile_groups(x,values,meta,alternatives)
primary <- read.delim(file.path(out,"tile_main_effects.tsv.gz"),colClasses = c(split = "character"))
effects <- bind_rows(primary,additional$effects)
stopifnot(!anyDuplicated(effects[c("split","direction","subset","flag","unit","normalization","metric")]))
print(effects %>% filter(split == "11",direction == "gain",subset == "distal_outside_ring",
                         flag == "both",metric == "frag_logmean") %>%
        select(unit,normalization,n,n_neighborhood,n_genes,effective_tiles,effect,lo,hi))
readr::write_tsv(effects,file.path(out,"tile_effects.tsv.gz"),num_threads = 1)
cat("Saved",nrow(primary),"primary and",nrow(additional$effects),"sensitivity results to",out,"\n")
