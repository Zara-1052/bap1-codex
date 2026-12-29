# 18_local_rna/section_18o_silent_dna.R
# How much of the signed DNA difference comes from tiles with no observed local RNA?
# Unit    One DNA-selected tile and its held-out mutant minus control DNA value, in pp
# Inputs  18a,j window and context fields and 18l RNA detection rules
# Outputs 18_local_rna/tables/tile_DNA_by_RNA.tsv.gz and silent_example.tsv.gz
# From research/R in cleave run   Rscript 18_local_rna/section_18o_silent_dna.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/tile_groups.R")
source("18_local_rna/dna_contribution.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
rna <- readRDS(file.path(out,"tile_per_window.rds"))
stopifnot(identical(x$chrom,rna$chrom),all(x$start == rna$start),all(x$end == rna$end))
subsets <- tile_subsets(x)[c("all","distal_outside_ring","distal_outside_ring_intergenic_2kb")]
flags <- tile_flags(x)[c("both","k4_alone","ring_alone","neither")]

# 18o.1  Trace the most distant dual-gain tiles
# Require zero fragments in all 14 libraries, then sum signed DNA effects.
# Every selected tile has the same mass here, independent of dyad count.
i <- which(x$gain11 & flags$both & subsets$distal_outside_ring_intergenic_2kb)
example <- data.frame(x[i,c("id","chrom","start","end","n","total_adult11")],
                      rna[i,c("ctrl_frag_raw","mut_frag_raw","zero_both")])
selected <- example$zero_both
numerator <- sum(example$total_adult11[selected])
denominator <- sum(example$total_adult11)
cat(sum(selected),"of",nrow(example),"tiles lack core RNA. Signed share",numerator/denominator,"\n")
print(chromosome_contribution(example$chrom,example$total_adult11,rep(1,nrow(example)),selected))
readr::write_tsv(example,file.path(out,"silent_example.tsv.gz"),num_threads = 1)

# 18o.2  Compare no detection, no repeated mutant detection and focal response
# Use each split's corresponding held-out DNA estimates. In the dyad
# sensitivity, multiply each effect by that tile's eligible CpG count.
selections <- list(zero_both = rna$zero_both,
   no_repeated_mutant = !(rna$mut_frag_raw >= 5 & rna$mut_frag_nlib >= 3),validated_focal = rna$train_test_focal)
results <- list()
for (fold in c("11","22","12","21")) {
  y <- x[[paste0("total_adult",fold)]]
  for (direction in c("gain","loss")) {
    screen <- x[[paste0(direction,fold)]]
    for (subset in names(subsets)) {
      for (flag in names(flags)) {
        idx <- which(screen & subsets[[subset]] & flags[[flag]])
        for (selection in names(selections)) {
          mask <- selections[[selection]][idx]
          if (!any(mask) || !any(!mask)) next
          for (weighting in c("tile","dyad")) {
            w <- if (weighting == "tile") rep(1,length(idx)) else x$n[idx]
            effect <- chromosome_contribution(x$chrom[idx],y[idx],w,mask)
            results[[length(results)+1L]] <- data.frame(split = fold,direction,subset,flag,selection,weighting,
                                                        n = length(idx),n_selected = sum(mask),effect)
          }
        }
      }
    }
  }
}
contribution <- bind_rows(results)
readr::write_tsv(contribution,file.path(out,"tile_DNA_by_RNA.tsv.gz"),num_threads = 1)
cat("Saved",nrow(contribution),"signed shares and DNA means with intervals to",out,"\n")
