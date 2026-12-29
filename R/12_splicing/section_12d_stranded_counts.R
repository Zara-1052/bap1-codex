# 12_splicing/section_12d_stranded_counts.R
# Is apparent RNA signal on the candidate gene's strand?
# Unit    Distinct fragment (query name) at one of 17 genes in one adult BAM
# Inputs  10a annotation and libraries, 12a target exons, indexed STAR BAMs
# Outputs 12_splicing/tables/adult_targeted_gene_body_counts.tsv and overlap audit
# From research/R in cleave run   Rscript 12_splicing/section_12d_stranded_counts.R

suppressPackageStartupMessages({library(Rsamtools); library(cigarillo); library(dplyr)})
source("12_splicing/read_blocks.R")
lab <- "/data2/rs_256/rnaseq/mouse/aligned"
out <- "12_splicing/tables"
models <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
features <- read.delim(file.path(out,"target_features.tsv.gz"))
adult <- read.delim("10_rna/tables/public_rnaseq_biology.tsv") %>%
  filter(stage == "adult") %>% select(sample = public_name, condition, age_days, sex)
targets <- filter(models, gene_id %in% features$gene_id)
stopifnot(nrow(targets) == 17, !anyDuplicated(targets$gene_id))

# 12d.1  Inspect nearby genes before assigning any fragments
# A same-strand neighbor makes a candidate fragment ambiguous. In the
# opposite orientation, inspect how much signal overlaps a different gene.
neighbor_regions <- function(target) {
  other <- models %>% filter(chrom == target$chrom, gene_id != target$gene_id,
                              start < target$end, end > target$start)
  same <- filter(other, strand == target$strand)
  opposite <- filter(other, strand != target$strand)
  # Retain the full neighboring region for eliminating same-strand ambiguity.
  # Restrict opposite-strand overlaps to the candidate's genomic interval.
  opposite$start <- pmax(opposite$start,target$start)
  opposite$end <- pmin(opposite$end,target$end)
  tx_exons <- filter(features,gene_id == target$gene_id,feature == "exon")
  exon_union <- IRanges::reduce(IRanges(tx_exons$start + 1L,tx_exons$end))
  list(same = same,opposite = opposite,exons = exon_union)
}
neighbors <- lapply(seq_len(nrow(targets)),function(i) neighbor_regions(targets[i, ]))
names(neighbors) <- targets$gene_symbol
print(neighbors$Slc23a1$opposite)
overlap_audit <- bind_rows(lapply(names(neighbors), function(gene) {
  regions <- neighbors[[gene]]
  bind_rows(same = regions$same, opposite = regions$opposite,.id = "relationship") %>%
    mutate(target = gene)
}))
readr::write_tsv(overlap_audit,file.path(out,"target_neighbors.tsv"),num_threads = 1)

# 12d.2  Assign blocks to their RNA strand before collapsing read names
# In an ISR library the first mate is antisense to the original RNA and the
# second mate is sense. Ignore reads lacking an unambiguous mate flag.
# A CIGAR skip by itself provides no aligned base within the target.
fragment_sets <- function(bam, target, regions) {
  reads <- unique_primary_reads(bam,target$chrom,target$start,target$end)
  first <- bitwAnd(reads$flag,64L) != 0L
  second <- bitwAnd(reads$flag,128L) != 0L
  reverse <- bitwAnd(reads$flag,16L) != 0L
  reads$source_strand <- ifelse((first & reverse) | (second & !reverse),"+","-")
  reads <- reads[first != second, ]
  blocks <- cigar_blocks(reads)
  # Return indices of *reads* with any aligned block overlapping intervals.
  touching <- function(intervals) {
    hits <- findOverlaps(blocks$ranges,intervals)
    unique(blocks$read_index[queryHits(hits)])
  }
  aligned <- touching(IRanges(target$start + 1L, target$end))
  sense <- aligned[reads$source_strand[aligned] == target$strand]
  antisense <- setdiff(aligned,sense)
  same <- touching(IRanges(regions$same$start + 1L,regions$same$end))
  opposite <- touching(IRanges(regions$opposite$start + 1L,regions$opposite$end))
  exonic <- touching(regions$exons)
  spliced <- which(grepl("N",reads$cigar,fixed = TRUE))
  # Count each query at most once. A single qualifying mate can exclude an
  # entire fragment on the same strand, even if the other mate is unique.
  sense_names <- unique(reads$qname[sense])
  ambiguous <- unique(reads$qname[intersect(sense,same)])
  retained <- setdiff(sense_names, ambiguous)
  exons <- intersect(retained,reads$qname[intersect(sense,exonic)])
  list(body = retained, exon = exons, intronic = setdiff(retained,exons),
       spliced = intersect(retained,reads$qname[intersect(sense,spliced)]),
       antisense = unique(reads$qname[antisense]),
       opposite_gene = unique(reads$qname[intersect(antisense,opposite)]),
       ambiguous = ambiguous)
}
example_bam <- file.path(lab,paste0(adult$sample[1],"_Aligned.sortedByCoord.out.bam"))
example <- fragment_sets(example_bam,filter(targets,gene_symbol == "Slc23a1"),neighbors$Slc23a1)
print(lengths(example))
print(head(example$opposite_gene))

# 12d.3  Apply the same rules to each gene and library
# Intronic-only here means no overlap with the union of annotated exons.
# This is a targeted sensitivity and is not a whole-genome re-normalization.
counts <- list()
for (i in seq_len(nrow(adult))) {
  bam <- file.path(lab,paste0(adult$sample[i],"_Aligned.sortedByCoord.out.bam"))
  for (j in seq_len(nrow(targets))) {
    gene <- targets[j, ]
    region <- neighbors[[gene$gene_symbol]]
    sets <- fragment_sets(bam,gene,region)
    numbers <- lengths(sets)
    stopifnot(numbers["body"] == numbers["intronic"] + numbers["exon"])
    counts[[length(counts)+1L]] <- data.frame(adult[i, ],
      gene[c("gene_symbol","gene_id","chrom","start","end","strand")],
      n_same_strand_overlapping_gene_regions = nrow(region$same),
      n_fragments_gene_body = numbers["body"], n_exon_any_fragments = numbers["exon"],
      n_intronic_only_fragments = numbers["intronic"], n_spliced_fragments = numbers["spliced"],
      n_antisense_fragments = numbers["antisense"],
      n_antisense_opposite_gene_overlap_fragments = numbers["opposite_gene"],
      n_ambiguous_same_strand_fragments = numbers["ambiguous"], row.names = NULL)
  }
  cat(adult$sample[i], nrow(targets), "genes\n")
}
gene_counts <- bind_rows(counts)
print(gene_counts %>% filter(gene_symbol %in% c("Slc23a1","Slc23a2")) %>%
        group_by(gene_symbol) %>% summarise(sense = sum(n_fragments_gene_body),
                antisense = sum(n_antisense_fragments),
                other_gene = sum(n_antisense_opposite_gene_overlap_fragments)))
readr::write_tsv(gene_counts,file.path(out,"adult_targeted_gene_body_counts.tsv"),num_threads = 1)
cat("Saved all animal-by-gene counts to",out,"\n")
