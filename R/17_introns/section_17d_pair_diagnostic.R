# 17_introns/section_17d_pair_diagnostic.R
# Historical discrepancy. Which aligned pairs does full overlap reject?
# Unit    One matched fragment, then a gene tenth and RNA orientation
# Inputs  17a SAF, M10 genes, original BAMs for controls and mutants 2 and 6
# Outputs 17_introns/tables/intron_direct.tsv.gz and intron_full_overlap_filter.tsv
# From research/R in mariner_env run   Rscript 17_introns/section_17d_pair_diagnostic.R

suppressPackageStartupMessages({library(Rsamtools); library(GenomicAlignments); library(dplyr)})
source("shared/formats.R")
input <- "17_introns/tables"
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
tools <- "/home/ubuntu/miniconda3/envs/cleave/bin"
# A local reference-free SAM encoding is retained only as an intermediate.
work <- file.path(Sys.getenv("TMPDIR"),"rna_overlap_diagnostic")
stopifnot(nzchar(Sys.getenv("TMPDIR")))
if (dir.exists(work)) stop("Use a new scratch destination for the diagnostic BAM")
dir.create(work,recursive = TRUE)
saf <- read.delim(file.path(input,"intron.saf"))
saf$gid <- sub("_.*", "", saf$GeneID)
saf$decile <- as.integer(sub(".*_", "", saf$GeneID))
genes <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv") %>%
  rename(gid = gene_id_unversioned) %>% filter(gid %in% saf$gid)
labels <- c("Dnmt1","Tet1","Tet2","Tet3","Syt1","Rims1","Mctp1","Zbtb20","Lsamp","Tiam1","Rbfox3")
diagnostic_genes <- c("Rims1","Dnmt1","Tet1","Lsamp")
samples <- c("RNAseqLateCtrl2","RNAseqLateCtrl6","RNAseqLateMut2","RNAseqLateMut6")

# 17d.1  Add ten reproducible draws from each strand
# Pandas used the older NumPy RandomState integer-seed stream. Draw indices
# only, without replacement. All gene eligibility and assignment is in R.
np <- reticulate::import("numpy",convert = FALSE)
random_index <- function(n,seed) {
  rng <- np$random$RandomState(as.integer(seed))
  as.integer(reticulate::py_to_r(rng$choice(as.integer(n),size = 10L,replace = FALSE))) + 1L
}
plus <- filter(genes,strand == "+")
minus <- filter(genes,strand == "-")
chosen <- bind_rows(filter(genes,gene_symbol %in% labels),plus[random_index(nrow(plus),198), ],
                    minus[random_index(nrow(minus),423), ]) %>% distinct(gid,.keep_all = TRUE)
print(chosen[c("gid","gene_symbol","strand")])
readr::write_tsv(chosen,file.path(input,"intron_diagnostic_genes.tsv"),num_threads = 1)

# 17d.2  Check the assignment by a different genomic operation
# Query only the gene, then ask whether every aligned block lies within a
# retained interval of one tenth. Splice skips are disallowed in both mates.
# This reproduces the earlier diagnostic's flags, without adding the whole-
# chromosome tally's QC-failure and same-chromosome conditions.
gene_pairs <- function(bam,gene,save_sam = FALSE) {
  window <- GRanges(gene$chrom,IRanges(gene$start+1L,gene$end))
  setup <- ScanBamParam(which = window,what = c("qname","flag","pos","cigar","mapq"),tag = "NH")
  raw <- scanBam(bam,param = setup)[[1]]
  # Flags 4, 8, 256 and 2048 mark unmapped, unmapped mate, secondary and
  # supplementary alignments respectively. Require a unique NH assignment.
  keep <- which(bitwAnd(raw$flag,4L+8L+256L+2048L) == 0L & raw$tag$NH == 1L &
                !grepl("N",raw$cigar,fixed = TRUE))
  reads <- data.frame(row = keep,query = raw$qname[keep],flag = raw$flag[keep],pos = raw$pos[keep],
                      cigar = raw$cigar[keep],mapq = raw$mapq[keep])
  reads$first <- bitwAnd(reads$flag,64L) != 0L
  reads$reverse <- bitwAnd(reads$flag,16L) != 0L
  stopifnot(all(reads$first != (bitwAnd(reads$flag,128L) != 0L)))
  reads$strand <- ifelse(reads$reverse == reads$first,"+","-")
  intervals <- saf[saf$gid == gene$gid, ]
  reference <- IRanges(intervals$Start,intervals$End)
  blocks <- cigarRangesAlongReferenceSpace(reads$cigar,pos = reads$pos,
                                           ops = c("M","=","X"),drop.empty.ranges = TRUE)
  owner <- rep(seq_len(nrow(reads)),elementNROWS(blocks))
  edges <- findOverlaps(unlist(blocks,use.names = FALSE),reference,type = "within")
  hit <- owner[queryHits(edges)]
  assigned <- intervals$decile[subjectHits(edges)]
  reads$tenth <- assigned[match(seq_len(nrow(reads)),hit)]
  fully_inside <- tabulate(hit,nbins = nrow(reads)) == elementNROWS(blocks)
  crosses <- unique(hit[assigned != reads$tenth[hit]])
  fully_inside[crosses] <- FALSE
  reads <- reads[fully_inside & !is.na(reads$tenth), ]
  # Pair by name only after testing each mate. Distinct mates must agree
  # on strand and tenth. A high-quality anchor suffices for the pair.
  second <- duplicated(reads$query)
  a <- which(!second)
  b <- which(second)
  stopifnot(!anyDuplicated(reads$query[b]))
  b <- b[match(reads$query[a],reads$query[b])]
  complete <- which(!is.na(b) & reads$tenth[a] == reads$tenth[b] &
                    reads$strand[a] == reads$strand[b] & pmax(reads$mapq[a],reads$mapq[b]) >= 30)
  a <- a[complete]
  b <- b[complete]
  stopifnot(all(reads$first[a] != reads$first[b]),all(reads$pos[a] <= reads$pos[b]))
  direction <- ifelse(reads$strand[a] == gene$strand, "sense","opposite")
  # Output all 20 categories including zeros for absent tenths.
  counts <- expand.grid(decile = 0:9,direction = c("sense","opposite"),stringsAsFactors = FALSE)
  hits <- table(factor(reads$tenth[a],0:9),factor(direction,c("sense","opposite")))
  counts$direct <- as.integer(hits)
  if (!save_sam) return(list(counts = counts))

  # Preserve the original reads for the four-gene full-overlap trial.
  a <- a[direction == "sense"]
  b <- b[direction == "sense"]
  region <- paste0(gene$chrom,":",gene$start+1L,"-",gene$end)
  lines <- system2(file.path(tools,"samtools"),c("view",shQuote(bam),region),stdout = TRUE)
  stopifnot(identical(raw$qname,sub("\\t.*","",lines)))
  selected_rows <- as.vector(rbind(reads$row[a],reads$row[b]))
  combined <- paste0(reads$cigar[a],reads$cigar[b])
  diagnostic <- data.frame(key = reads$query[a],label = paste(gene$gid,reads$tenth[a],sep = "_"),
    name = gene$gene_symbol, overlaps = reads$pos[a] + cigarWidthAlongReferenceSpace(reads$cigar[a]) > reads$pos[b],
    clipped = grepl("S",combined,fixed = TRUE),insertion = grepl("I",combined,fixed = TRUE),
    deletion = grepl("D",combined,fixed = TRUE))
  list(counts = counts,flags = diagnostic,lines = lines[selected_rows])
}

# 17d.3  Work through all 31 genes in four adult libraries
direct <- details <- sam <- list()
for (sample in samples) {
  bam <- file.path(bam_dir,paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  for (i in seq_len(nrow(chosen))) {
    gene <- chosen[i, ]
    capture <- sample == "RNAseqLateCtrl2" && gene$gene_symbol %in% diagnostic_genes
    result <- gene_pairs(bam,gene,save_sam = capture)
    direct[[length(direct)+1L]] <- data.frame(gid = gene$gid,symbol = gene$gene_symbol,
                                              strand = gene$strand,sample,result$counts)
    if (capture) {
      details[[gene$gene_symbol]] <- result$flags
      sam[[gene$gene_symbol]] <- result$lines
    }
  }
  cat(sample,"cumulative comparisons",length(direct)*20L,"\n")
}
readr::write_tsv(bind_rows(direct),file.path(input,"intron_direct.tsv.gz"),num_threads = 1)

# 17d.4  Identify rejected fragments in the same library
# Pair the two SAM rows adjacently as in the historical trial. The CORE file
# identifies each reason at the query-name level. No stored assignments enter.
selected <- chosen %>% filter(gene_symbol %in% diagnostic_genes) %>% arrange(chrom,start)
all_pairs <- bind_rows(details[selected$gene_symbol])
stopifnot(!anyDuplicated(all_pairs$key))
selected_saf <- saf[saf$gid %in% selected$gid,1:5]
saf_path <- file.path(work,"selected.saf")
write.table(selected_saf,saf_path,sep = "\t",quote = FALSE,row.names = FALSE)
source_bam <- file.path(bam_dir,"RNAseqLateCtrl2_Aligned.sortedByCoord.out.bam")
header <- system2(file.path(tools,"samtools"),c("view","-H","--no-PG",source_bam),stdout = TRUE)
sam_path <- file.path(work,"selected.sam")
bam_path <- file.path(work,"selected.bam")
writeLines(c(header,unlist(sam[selected$gene_symbol],use.names = FALSE)),sam_path)
status <- system2(file.path(tools,"samtools"),c("view","-b","-o",bam_path,sam_path))
stopifnot(status == 0L)
args <- c("-p","--countReadPairs","-B","-Q","30","-s","2","--nonSplitOnly","--fracOverlap","1",
          "-F","SAF","-a",saf_path,"--tmpDir",work,"-T","1","-o",file.path(work,"counts.tsv"),
          "-R","CORE","--Rpath",work,bam_path)
cat("featureCounts",paste(args,collapse = " "),"\n")
stopifnot(system2(file.path(tools,"featureCounts"),shQuote(args)) == 0L)
outcomes <- read.delim(file.path(work,"selected.bam.featureCounts"),header = FALSE,
                       col.names = c("key","reason","count","assigned_to"))
stopifnot(setequal(outcomes$key,all_pairs$key),!anyDuplicated(outcomes$key))
audit <- left_join(all_pairs,outcomes,by = "key",relationship = "one-to-one")
accepted <- audit$reason == "Assigned"
stopifnot(all(audit$label[accepted] == audit$assigned_to[accepted]))
result <- audit %>% count(overlaps,clipped,insertion,deletion,reason)
print(result)
readr::write_tsv(result,file.path(input,"intron_full_overlap_filter.tsv"),num_threads = 1)
readr::write_tsv(audit,file.path(input,"intron_full_overlap_pairs.tsv.gz"),num_threads = 1)
