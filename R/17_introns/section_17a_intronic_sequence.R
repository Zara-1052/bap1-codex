# 17_introns/section_17a_intronic_sequence.R
# Which parts of a long gene can report its own intronic RNA?
# Unit    A non-overlapping genomic piece within one transcriptional tenth
# Inputs  10a M10 genes, complete M10 GTF, mm10 lengths and both blacklists
# Outputs 17_introns/tables/intron.saf, intron_regions.tsv.gz and m10_features.rds
# From research/R in cleave run   Rscript 17_introns/section_17a_intronic_sequence.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
out <- "17_introns/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
gtf <- "/data2/rs_256/rnaseq/mouse/gencode.vM10.annotation.gtf"
fai <- "/data2/codex/work/reference_data/mm10.fa.fai"
masks <- "/data2/codex/repos/mariner_hi-c"
minimum_length <- 30000L
buffer <- 100L
autosomes <- paste0("chr",1:19)
chromosomes <- read.delim(fai,header = FALSE)
chrom_lengths <- setNames(chromosomes[[2]],chromosomes[[1]])
stopifnot(all(autosomes %in% names(chrom_lengths)))
genes <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv") %>%
  filter(chrom %in% autosomes) %>% rename(gid = gene_id_unversioned)
stopifnot(!anyDuplicated(genes$gid))

# 17a.1  Read all autosomal exons, including noncoding and short genes
# Retain parent IDs so a later junction sensitivity can distinguish an
# intron shared across transcripts from one exclusive to one transcript.
read_m10 <- function(path) {
  stream <- file(path,"rt")
  on.exit(close(stream))
  output <- list()
  repeat {
    lines <- readLines(stream,n = 50000L)
    if (!length(lines)) break
    keep <- grepl("^chr([1-9]|1[0-9])\\t[^\\t]+\\t(gene|transcript|exon)\\t",lines,perl = TRUE)
    if (!any(keep)) next
    d <- data.table::fread(text = paste(lines[keep],collapse = "\n"), header = FALSE,
      sep = "\t", quote = "", data.table = FALSE,nThread = 1,
      col.names = c("chrom","source","kind","left","end","score","strand","phase","attributes"))
    attr_text <- function(name) {
      location <- regexpr(paste0('(?<=\\b',name,' ")[^"]+'),d$attributes,perl = TRUE)
      unname(ifelse(location == -1L, NA_character_,
                    substring(d$attributes,location,location + attr(location,"match.length") - 1L)))
    }
    exon_number <- regexpr("(?<=exon_number )[0-9]+",d$attributes,perl = TRUE)
    numbers <- rep(NA_integer_,nrow(d))
    numbers[exon_number != -1L] <- as.integer(regmatches(d$attributes,exon_number))
    output[[length(output)+1L]] <- data.frame(chrom = d$chrom, kind = d$kind,start = d$left - 1L,
      end = d$end,strand = d$strand,gene_id = attr_text("gene_id"),gene_name = attr_text("gene_name"),
      transcript_id = attr_text("transcript_id"),exon_number = numbers,gene_type = attr_text("gene_type"))
  }
  bind_rows(output)
}
features <- read_m10(gtf)
print(table(features$kind))
stopifnot(identical(features$gene_id[features$kind == "gene"],genes$gene_id),
          !anyNA(features$transcript_id[features$kind == "exon"]))
saveRDS(features,file.path(out,"m10_features.rds"))
exons <- filter(features,kind == "exon")

# 17a.2  Subtract buffered exons and any overlap with a second gene
# Start with zero-based half-open spans. GRanges uses one-based inclusive
# coordinates. Subtracting every pairwise gene intersection on either strand
# leaves only regions unambiguous under this annotation.
bed_ranges <- function(path) {
  d <- read.delim(file.path(masks,path),header = FALSE)
  GRanges(d[[1]],IRanges(d[[2]] + 1L,d[[3]]))
}
cre <- bed_ranges("tads/cre_artifact_blacklist.bed")
artifact <- bed_ranges("abc/reference/mm10_merged_blacklist.bed")
spans <- GRanges(genes$chrom,IRanges(genes$start + 1L,genes$end))
matches <- findOverlaps(spans,spans)
matches <- matches[queryHits(matches) < subjectHits(matches)]
shared <- pintersect(spans[queryHits(matches)],spans[subjectHits(matches)])
mcols(shared) <- NULL
padded <- unique(GRanges(exons$chrom,IRanges(pmax(0L,exons$start-buffer)+1L,
                            pmin(exons$end+buffer,chrom_lengths[exons$chrom]))))
excluded <- reduce(c(shared,padded,cre,artifact), ignore.strand = TRUE)
cat(length(shared),"gene intersections,",length(padded),"unique buffered exons,",
    length(excluded),"merged masks\n")

# 17a.3  Tenth zero lies next to the TSS on either strand
# Reject whole genes touching the Cre mask. For the second blacklist only
# subtract the affected sequence. Retain the original start and end when
# assigning tenths, so masking never rescales the gene.
selected <- genes[genes$end - genes$start >= minimum_length &
                    genes$biotype == "protein_coding" & !overlapsAny(spans,cre), ]
tenths <- bind_rows(lapply(0:9, function(i) {
  offset <- ifelse(selected$strand == "+", i, 9L-i)
  width <- selected$end - selected$start
  data.frame(gid = selected$gid, chrom = selected$chrom, strand = selected$strand, decile = i,
             start = selected$start + floor(width * offset / 10),
             end = selected$start + floor(width * (offset+1L) / 10))
}))
print(filter(tenths, gid == selected$gid[1]))

# 17a.4  Intersect tenths with the remaining sequence
# Use unmasked gaps per chromosome instead of joining touching tenths.
# A key can have many pieces. Count each base in just one piece.
pieces <- lapply(autosomes,function(chr) {
  x <- filter(tenths,chrom == chr)
  remaining <- gaps(ranges(excluded[seqnames(excluded) == chr]), start = 1L,end = chrom_lengths[[chr]])
  intervals <- IRanges(x$start + 1L,x$end)
  hits <- findOverlaps(intervals,remaining)
  part <- pintersect(intervals[queryHits(hits)], remaining[subjectHits(hits)])
  result <- x[queryHits(hits),c("chrom","strand","gid","decile")]
  result$start <- start(part) - 1L
  result$end <- end(part)
  result
})
pieces <- bind_rows(pieces) %>% arrange(chrom,start,end) %>% mutate(GeneID = paste(gid,decile,sep = "_"))
retained <- GRanges(pieces$chrom,IRanges(pieces$start+1L,pieces$end))
parents <- findOverlaps(retained,spans)
stopifnot(all(width(retained) > 0L),isDisjoint(retained),!any(overlapsAny(retained,excluded)),
          length(parents) == length(retained),
          all(pieces$gid[queryHits(parents)] == genes$gid[subjectHits(parents)]))
regions <- pieces %>% group_by(GeneID,gid,decile) %>%
  summarise(length = sum(end-start),pieces = n(),.groups = "drop")
saf <- pieces %>% transmute(GeneID,Chr = chrom,Start = start + 1L,End = end,Strand = strand)
data.table::fwrite(saf,file.path(out,"intron.saf"),sep = "\t",quote = FALSE,nThread = 1)
readr::write_tsv(regions,file.path(out,"intron_regions.tsv.gz"),num_threads = 1)
cat(nrow(selected),"coding genes outside Cre,",n_distinct(regions$gid),"with sequence,",
    nrow(regions),"tenths,",sum(regions$length),"bases\n")
cat("Saved the annotation and denominators to",out,"\n")
