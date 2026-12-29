# 17_introns/section_17f_splice_junctions.R
# Can exon-junction observations support a separate estimate of spliced RNA?
# Unit    A unique annotated intron boundary pair and read-pair name, then gene
# Inputs  17a M10 exon rows, 19e lab100 eligible genes, 12c Dnmt3a controls,
#         14 adult STAR junction lists and indexed BAMs
# Outputs 17_introns/tables/junction_{support,counts,sources,checks}
# From research/R in mariner_env run   Rscript 17_introns/section_17f_splice_junctions.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicAlignments);library(dplyr)})
source("shared/formats.R")
source("12_splicing/read_blocks.R")
out <- "17_introns/tables"
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
annotation <- readRDS(file.path(out,"m10_features.rds"))
genes <- read.delim("19_long_genes/tables/lab100_genes.tsv.gz",quote = "",na.strings = c("","NA"))
targets <- filter(genes,main)
metadata <- read.delim("10_rna/tables/public_rnaseq_biology.tsv") %>%
  filter(stage == "adult") %>% arrange(condition,public_name)
diagnostic <- read.delim("12_splicing/tables/dnmt3a_isoform_junctions_per_sample.tsv")
key <- c("chrom","start","end","code")
seed <- 79453L
stopifnot(!anyDuplicated(targets$gene_id),!anyDuplicated(metadata$public_name))

# 17f.1  A junction is the exact gap between adjacent exons of a transcript
# Exons are sorted in genomic order for both strands. The strand code is
# part of the join key. Only genes with one or more exon records count.
exons <- filter(annotation,kind == "exon") %>% arrange(chrom,gene_id,transcript_id,strand,start,end)
tx_counts <- exons %>% distinct(chrom,gene_id,transcript_id,strand) %>% count(gene_id,name = "ntx")
next_exon <- which(exons$transcript_id[-1] == head(exons$transcript_id,-1L) &
                   exons$gene_id[-1] == head(exons$gene_id,-1L))
before <- exons[next_exon, ]
after <- exons[next_exon+1L, ]
stopifnot(all(before$chrom == after$chrom),all(before$strand == after$strand),all(before$end <= after$start))
pairs <- data.frame(chrom = before$chrom,start = before$end,end = after$start,
  code = ifelse(before$strand == "+",1L,2L),gene_id = before$gene_id,tx = before$transcript_id) %>%
  filter(start < end) %>% distinct()
# Exclude a junction shared between genes even if both have the same strand.
parents <- count(pairs,chrom,start,end,code,gene_id,name = "observed_tx") %>%
  add_count(chrom,start,end,code,name = "n_parents")
shared <- filter(parents,n_parents > 1)
gaps <- parents %>% filter(n_parents == 1L,gene_id %in% targets$gene_id |
                           (chrom == "chr12" & start %in% c(3873428,3891860))) %>%
  select(-n_parents) %>% left_join(tx_counts,by = "gene_id",relationship = "many-to-one") %>%
  mutate(universal = ntx == observed_tx) %>% arrange(chrom,start,end,code) %>%
  select(all_of(key),gene_id,ntx,observed_tx,universal)
stopifnot(!anyDuplicated(gaps[key]),all(gaps$observed_tx >= 1L & gaps$observed_tx <= gaps$ntx))
cat(nrow(distinct(parents,chrom,start,end,code)),"junctions,",
    nrow(distinct(shared,chrom,start,end,code)),"with multiple parents,",nrow(gaps),"retained for review\n")
print(head(gaps))
readr::write_tsv(shared,file.path(out,"junction_ambiguous_parents.tsv.gz"),num_threads = 1)

# 17f.2  Reindex every STAR list to the same annotation
# STAR reports one-based inclusive introns. Subtract one from the start
# only. Missing entries contribute zero unique junction observations.
key_value <- function(x) paste(x$chrom,x$start,x$end,x$code)
requested <- key_value(gaps)
sources <- list()
for (i in seq_len(nrow(metadata))) {
  sample <- metadata$public_name[i]
  path <- file.path(bam_dir,paste0(sample,"_SJ.out.tab"))
  sj <- data.table::fread(path,header = FALSE,nThread = 1,data.table = FALSE,
        col.names = c(key,"motif","db","unique","multi","overhang"))
  sj$start <- sj$start-1L
  stopifnot(all(sj$code %in% 0:2),all(sj$start >= 0 & sj$start < sj$end),
            all(sj$unique >= 0),!anyDuplicated(sj[key]))
  observed <- sj$unique[match(requested,key_value(sj))]
  gaps[[sample]] <- coalesce(observed,0L)
  previous <- filter(diagnostic,.data$sample == .env$sample)
  for (name in c("long","short")) {
    left <- if (name == "long") 3873428 else 3891860
    j <- which(gaps$chrom == "chr12" & gaps$start == left & gaps$end == 3895542)
    stopifnot(length(j) == 1L,gaps[[sample]][j] == previous[[paste0(name,"_diagnostic_STAR")]],
              gaps[[sample]][j] == previous[[paste0(name,"_diagnostic_BAM_fragments")]])
  }
  sources[[sample]] <- data.frame(sample,condition = metadata$condition[i],accession = metadata$accession[i],
      source = path,sha256 = digest::digest(file = path,algo = "sha256"),bytes = file.size(path),reported = nrow(sj),
      all_unique_observations = sum(sj$unique),target_observations = sum(gaps[[sample]][gaps$gene_id %in% targets$gene_id]))
  cat(sample,nrow(sj),"reported,",sources[[sample]]$target_observations,"target observations\n")
}
support <- filter(gaps,gene_id %in% targets$gene_id)
gene <- targets[match(support$gene_id,targets$gene_id), ]
stopifnot(all(support$chrom == gene$chrom),all(support$code == ifelse(gene$strand == "+",1L,2L)))
readr::write_tsv(bind_rows(sources),file.path(out,"junction_sources.tsv"))
readr::write_tsv(support,file.path(out,"junction_support.tsv.gz"),num_threads = 1)

# 17f.3  Check positive observations against their actual RNA fragments
# Select eight per strand from the same library-specific ordered rows, with
# the legacy NumPy generator. Count an exact N operation once per pair.
np <- reticulate::import("numpy",convert = FALSE)
bam_support <- function(bam,junction) {
  reads <- unique_primary_reads(bam,junction$chrom,junction$start-1L,junction$start)
  skips <- cigarRangesAlongReferenceSpace(reads$cigar,pos = reads$pos,ops = "N",drop.empty.ranges = TRUE)
  owner <- rep(seq_len(nrow(reads)),elementNROWS(skips))
  skipped <- unlist(skips,use.names = FALSE)
  exact <- start(skipped)-1L == junction$start & end(skipped) == junction$end
  length(unique(reads$qname[owner[exact]]))
}
checks <- list()
for (i in seq_len(nrow(metadata))) {
  sample <- metadata$public_name[i]
  bam <- file.path(bam_dir,paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  for (strand in 1:2) {
    eligible <- which(support$code == strand & support[[sample]] > 0L)
    rng <- np$random$RandomState(seed+i-1L)
    index <- as.integer(reticulate::py_to_r(rng$choice(length(eligible),size = 8L,replace = FALSE)))+1L
    example <- support[eligible[index], ]
    observed <- vapply(seq_len(nrow(example)),function(j) bam_support(bam,example[j, ]),integer(1))
    checks[[length(checks)+1L]] <- data.frame(sample,example[c(key,"gene_id")],star = example[[sample]],bam = observed)
  }
}
audit <- bind_rows(checks)
readr::write_tsv(audit,file.path(out,"junction_checks.tsv"))
if (any(audit$star != audit$bam)) {print(filter(audit,star != bam));stop("Check STAR versus BAM counts")}

# 17f.4  A gene without a matching gap remains in both gene matrices
# The universal sensitivity uses only gaps present in every transcript.
# Summing over junctions counts observations, not distinct RNA molecules.
totals <- lapply(c("all","universal"),function(rule) {
  d <- filter(support,rule == "all" | universal)
  x <- d %>% group_by(gene_id) %>% summarise(across(all_of(metadata$public_name),sum),
                                             n_junctions = n(),.groups = "drop")
  result <- left_join(select(targets,gene_id),x,by = "gene_id",relationship = "one-to-one")
  result[is.na(result)] <- 0L
  cat(rule,sum(result$n_junctions > 0L),"genes with junctions,",
      sum(rowMeans(result[metadata$public_name]) >= 10),"with mean >=10 observations\n")
  mutate(result,rule = rule)
})
readr::write_tsv(bind_rows(totals),file.path(out,"junction_counts.tsv.gz"),num_threads = 1)
cat(nrow(audit),"direct agreement checks saved under",out,"\n")
