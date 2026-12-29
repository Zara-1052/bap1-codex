# From research/R run   Rscript verification/rna/check_12abc.R
source("verification/rna/check_table.R")
sheets <- c("adult_original_alignment_qc",
            "bap1_exon_coverage","bap1_splice_junctions","bap1_deletion_per_library",
            "dnmt3a_transcript_annotation","dnmt3a_junction_annotation",
            "dnmt3a_isoform_junctions_per_sample","tet_isoform_annotation",
            "tet_isoform_features","tet_isoform_per_library")
checks <- do.call(rbind,lapply(sheets,function(name) {
  file <- paste0(name, ".tsv")
  compare_sheet(file.path("12_splicing/tables",file),file.path("../investigations/rna/tables",file),
                name,exact = c("start","end","intron_start","intron_end","STAR_final_command"))
}))
write_checks(checks,"verification/rna/12abc.tsv")
x <- read.delim("../investigations/rna/tables/bap1_exon_coverage.tsv")
d <- read.delim("../investigations/rna/tables/bap1_deletion_per_library.tsv")
x$ratio <- x$per_base_depth / d$other_exons_depth[match(x$sample,d$sample)]
p <- read.delim("12_splicing/tables/bap1_plot_profiles.tsv")
s <- read.delim("12_splicing/tables/bap1_plot_points.tsv")
means <- read.delim("12_splicing/tables/bap1_plot_means.tsv")
stopifnot(identical(x$sample,p$sample),identical(x$exon,p$exon),max(abs(x$ratio - p$relative_depth)) < 1e-12)
expected <- aggregate(ratio ~ condition + exon,x,mean)
expected <- expected[order(expected$condition,expected$exon), ]
stopifnot(max(abs(expected$ratio - means$mean_depth)) < 1e-12)
d <- d[match(s$sample,d$sample), ]
stopifnot(max(abs(d$floxed_vs_other_depth - s$floxed_vs_other_depth)) < 1e-12,
          all(s$junction_5_to_13_distinct_BAM_fragments == d$junction_5_to_13_distinct_BAM_fragments))
cat("Bap1 profiles, summaries and deletion-junction plot values checked\n")
