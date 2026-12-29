# 17_introns/section_17e2_first_stop.R
# Historical diagnostic. Why did the direct intron check stop after writing a result?
# Unit    Gene tenth, RNA orientation and library
# Inputs  17e strict, aligned and direct counts in intron_pairs_check.tsv.gz
# Outputs 17_introns/tables/{first_intron_check,orientation_totals,first_difference}.tsv
# From research/R run   Rscript 17_introns/section_17e2_first_stop.R

suppressPackageStartupMessages(library(dplyr))
out <- "17_introns/tables"
cells <- read.delim(file.path(out,"intron_pairs_check.tsv.gz"))
keys <- c("gid","sample","direction","decile")
stopifnot(!anyDuplicated(cells[keys]),all(cells$difference==cells$direct-cells$featureCounts))

# 17e2.1  The original check expected equality in every cell
# Both methods count paired reads. The full-overlap test also uses
# unaligned sequence in the required fragment length. Preserve the
# first ten disagreements in the original sample and gene order.
counts <- cells %>% group_by(direction,strand) %>%
  summarise(direct=sum(direct),featureCounts=sum(featureCounts),
            aligned=sum(htslib),.groups="drop")
print(counts)
first <- cells %>% filter(difference!=0L) %>% slice_head(n=10)
print(first)
readr::write_tsv(counts,file.path(out,"orientation_totals.tsv"),num_threads=1)
readr::write_tsv(first,file.path(out,"first_difference.tsv"),num_threads=1)

# 17e2.2  Separate the strict trial from the aligned-pair estimator
# The revised diagnostic requires positive counts and rules out a
# featureCounts excess. It still requires the *aligned* count to
# recover every fragment in this direct check.
observed <- nrow(cells)>0L && sum(cells$direct)>0 && sum(cells$featureCounts)>0
decisions <- data.frame(
  comparison=c("earlier_strict_equality","revised_strict_subset","aligned_equality"),
  cells=nrow(cells),positive_counts=observed,
  violations=c(sum(cells$difference!=0L),sum(cells$difference<0L),
               sum(cells$direct!=cells$htslib)))
decisions$pass <- decisions$violations==0L &
  (decisions$comparison=="earlier_strict_equality" | decisions$positive_counts)
print(decisions)
readr::write_tsv(decisions,file.path(out,"first_intron_check.tsv"),num_threads=1)
cat("Saved the historical check and the two replacement tests to",out,"\n")
