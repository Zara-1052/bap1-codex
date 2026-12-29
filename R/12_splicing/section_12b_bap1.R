# 12_splicing/section_12b_bap1.R
# Does adult nuclear RNA show the expected exon 5 to 13 Bap1 junction?
# Unit    Aligned bases per exon and distinct query names per splice event
# Inputs  10a metadata, 12a GTF features, 14 indexed adult BAMs and STAR junctions
# Outputs 12_splicing/tables/bap1_*.tsv and figures/12b_bap1_deletion.pdf
# From research/R in cleave run   Rscript 12_splicing/section_12b_bap1.R

suppressPackageStartupMessages({
  library(Rsamtools)
  library(cigarillo)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("12_splicing/read_blocks.R")
lab <- "/data2/rs_256/rnaseq/mouse/aligned"
out <- "12_splicing/tables"
figures <- "12_splicing/figures"
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
transcript <- "ENSMUST00000022458.10"
floxed_exons <- 6:12
write_tsv <- function(x, name) {
  readr::write_tsv(x,file.path(out,paste0(name,".tsv")),na = "",num_threads = 1)
  cat(name,nrow(x),"rows\n")
}

# 12b.1  Define diagnostic junctions before counting
# In the principal vM10 Bap1 transcript, exon 5 normally joins exon 6.
# Joining exon 5 directly to exon 13 skips the entire floxed segment.
features <- read.delim(file.path(out,"target_features.tsv.gz"))
exons <- features %>% filter(transcript_id == transcript, feature == "exon") %>%
  arrange(exon) %>% select(exon, chrom, start, end)
stopifnot(identical(exons$exon, 1:17), all(exons$chrom == "chr14"))
junctions <- data.frame(donor_exon = c(5,12,5,4,13), acceptor_exon = c(6,13,13,5,14))
junctions$intron_start <- exons$end[junctions$donor_exon]
junctions$intron_end <- exons$start[junctions$acceptor_exon]
print(junctions)
adult <- read.delim("10_rna/tables/public_rnaseq_biology.tsv") %>%
  filter(stage == "adult") %>% select(sample = public_name, condition, age_days, sex)

# 12b.2  Walk through one mutant library
# A single read can contain several skipped intervals. A matched mate pair
# supporting the same junction contributes two reads but only one fragment.
bap1_reads <- function(sample) {
  bam <- file.path(lab, paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  unique_primary_reads(bam, "chr14", min(exons$start), max(exons$end))
}
example_id <- adult$sample[which(adult$condition == "mut")[1]]
example_reads <- bap1_reads(example_id)
example_events <- splice_events(example_reads)
deletion <- filter(example_events, intron_start == exons$end[5], intron_end == exons$start[13])
print(head(filter(example_reads, qname %in% deletion$qname)))
cat(example_id,nrow(deletion),"supporting reads and",n_distinct(deletion$qname),"fragments\n")

# 12b.3  Count aligned bases and query names in every animal
# Use the sum of widths in each exon family as the denominator, not a mean
# of exon means. Capture STAR's independently retained splice counts too.
depths <- splices <- comparisons <- list()
for (i in seq_len(nrow(adult))) {
  sample <- adult$sample[i]
  reads <- bap1_reads(sample)
  bases <- aligned_bases(exons, cigar_blocks(reads))
  widths <- exons$end - exons$start
  depths[[sample]] <- cbind(adult[rep(i,nrow(exons)), ],exons,
                            aligned_bases = bases, per_base_depth = bases / widths)
  events <- splice_events(reads)
  observed <- events %>% group_by(intron_start,intron_end) %>%
    summarise(unique_primary_BAM_reads = n(), distinct_BAM_fragments = n_distinct(qname), .groups = "drop")
  star <- star_junctions(file.path(lab,paste0(sample,"_SJ.out.tab")), "chr14") %>%
    select(intron_start, intron_end, STAR_unique_reads = unique_reads,
           STAR_multimapping_reads = multimapping_reads, STAR_annotated = annotated)
  summary <- junctions %>%
    left_join(observed,by = c("intron_start","intron_end"),relationship = "one-to-one") %>%
    left_join(star,by = c("intron_start","intron_end"),relationship = "one-to-one") %>%
    mutate(across(c(unique_primary_BAM_reads,distinct_BAM_fragments,STAR_unique_reads,
                    STAR_multimapping_reads), ~coalesce(.x,0L)))
  splices[[sample]] <- cbind(adult[rep(i,nrow(junctions)), ],summary)
  skip <- filter(summary,donor_exon == 5,acceptor_exon == 13)
  deleted <- exons$exon %in% floxed_exons
  floxed <- sum(bases[deleted]) / sum(widths[deleted])
  remaining <- sum(bases[!deleted]) / sum(widths[!deleted])
  comparisons[[sample]] <- data.frame(adult[i, ], floxed_exons_depth = floxed,
    other_exons_depth = remaining, floxed_vs_other_depth = floxed / remaining,
    junction_5_to_13_unique_BAM_reads = skip$unique_primary_BAM_reads,
    junction_5_to_13_distinct_BAM_fragments = skip$distinct_BAM_fragments)
}
exon_coverage <- bind_rows(depths)
junction_counts <- bind_rows(splices)
sample_ratios <- bind_rows(comparisons)
print(sample_ratios[c("sample","floxed_vs_other_depth","junction_5_to_13_distinct_BAM_fragments")])
write_tsv(exon_coverage,"bap1_exon_coverage")
write_tsv(junction_counts,"bap1_splice_junctions")
write_tsv(sample_ratios,"bap1_deletion_per_library")

# 12b.4  View coverage loss alongside the positive splice evidence
# RNA outside the floxed region may persist in a mutant library. Exon depth
# and splice evidence each describe the bulk preparation.
profiles <- exon_coverage %>%
  left_join(select(sample_ratios,sample,other_exons_depth), by = "sample", relationship = "many-to-one") %>%
  mutate(relative_depth = per_base_depth / other_exons_depth)
means <- profiles %>% group_by(condition, exon) %>%
  summarise(mean_depth = mean(relative_depth), .groups = "drop")
points <- sample_ratios %>% arrange(sample) %>% group_by(condition) %>%
  mutate(x = ifelse(condition == "ctrl",0,1) + seq(-.13,.13,length.out = n()),
         group_ratio = mean(floxed_vs_other_depth)) %>% ungroup()
write_tsv(profiles,"bap1_plot_profiles")
write_tsv(means,"bap1_plot_means")
write_tsv(points,"bap1_plot_points")
colours <- scale_colour_manual(values = c(ctrl = "#21618C",mut = "#BE4D39"),
                               labels = c("Control","Mutant"), name = NULL)
profile_plot <- ggplot(profiles, aes(exon,relative_depth,colour = condition)) +
  annotate("rect", xmin = 5.5,xmax = 12.5,ymin = -Inf,ymax = Inf,fill = "grey93") +
  geom_line(aes(group = sample),alpha = .24,linewidth = .45) +
  geom_line(data = means,aes(y = mean_depth),linewidth = 1) +
  scale_x_continuous(breaks = seq(1,17,2)) + colours +
  labs(x = "Bap1 exon", y = "Exon depth / retained depth") +
  theme_classic() + theme(legend.position = "top")
markers <- scale_x_continuous(breaks = 0:1, labels = c("Ctrl","Mut"), limits = c(-.35,1.35))
ratio_plot <- ggplot(points,aes(x,floxed_vs_other_depth,colour = condition)) +
  geom_point(size = 2.2) +
  geom_segment(data = distinct(points,condition,group_ratio),
    aes(x = ifelse(condition == "ctrl",0,1) - .18,xend = ifelse(condition == "ctrl",0,1) + .18,
        y = group_ratio,yend = group_ratio)) + colours + markers +
  labs(x = NULL,y = "Floxed / retained depth") +
  theme_classic() + theme(legend.position = "none")
splice_plot <- ggplot(points,aes(x,junction_5_to_13_distinct_BAM_fragments,colour = condition)) +
  geom_point(size = 2.2) + colours + markers +
  labs(x = NULL,y = "Fragments at exon 5 to 13 junction") +
  theme_classic() + theme(legend.position = "none")
panel <- (profile_plot | ratio_plot | splice_plot) + plot_layout(widths = c(2.35,1,1)) +
  plot_annotation(title = "Mutant nuclear RNA skips Bap1 exons 6–12 in adult cerebellum",
                  subtitle = "Shading marks floxed exons. Thin lines and points show individual animals.")
ggsave(file.path(figures,"12b_bap1_deletion.pdf"),panel,width = 10.6,height = 4.2,device = cairo_pdf)
