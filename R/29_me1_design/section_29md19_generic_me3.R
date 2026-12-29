# 29_me1_design/section_29md19_generic_me3.R
# Do either of the two generic H3K27me3 tracks match the displayed me3 paths at all three loci?
# Unit    one displayed control or mutant trace and one candidate BigWig in the interior of an exon-aligned panel
# Inputs  29md17 genomic registration and the 02a reference file manifest
# Outputs 29_me1_design/tables/ figure_me3_vertices.tsv and generic input identities
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md19_generic_me3.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/browser_profiles.R")
source("29_me1_design/reference_tracks.R")
out <- design_root
loci <- browser_loci()
# The emitted page positions passed through a shortest-decimal
# export. Feed that same representation to the source reader.
paths <- as.data.table(reparse_decimal(fread(file.path(out,"figure_D_projected.tsv.gz"),dec=".")))
files <- reference_files()

# 29md19.1  Preserve both genotype pairings for both candidates ----
# The generic track names do not identify a source sample.
# Compare native runs under the same vertex rule as 29md18
# before drawing any inference about specific preparations.
tests <- list()
for (i in seq_len(nrow(files))) for (j in seq_len(nrow(loci))) {
  locus <- loci[j]
  intervals <- read_bigwig(files$path[i],locus$chrom,floor(locus$left),floor(locus$right)+1L)
  source <- list(mid=(intervals$start+intervals$end)/2,height=intervals$value)
  for (gt in c("ctrl","mut")) {
    trace <- trace_profile(paths,locus$gene,gt,"adult")
    comparison <- match_vertices(trace,source,locus$left+500,locus$right-500)
    tests[[length(tests)+1L]] <- cbind(file=files$group[i],depicted=gt,locus=locus$gene,comparison)
  }
}
table <- rbindlist(tests)
print(table[,.(locus,file,depicted,match,vertices,fraction,match_r)])
write_precise(table,file.path(out,"figure_me3_vertices.tsv"))
write_precise(files,file.path(out,"figure_me3_input.tsv"))
cat("Saved",nrow(table),"paired source comparisons in",out,"\n")
