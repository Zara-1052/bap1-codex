# 43_specificity/section_43a_sequence.R
# Could sequence or CpG availability distinguish the ATAC comparison groups?
# Unit: one eligible adult ATAC summit and its central and outer DNA windows.
# Inputs: 40a ATAC metadata, 01b CpGs and BSgenome mm10 (04a).
# Outputs: 43_specificity/tables/sequence.rds and sequence_summary.tsv.
# Working directory: research/R
# Rscript 43_specificity/section_43a_sequence.R

source("shared/measurements.R")
source("shared/precision.R")
tables <- "43_specificity/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
atac <- readRDS("40_spatial/panels/atac_metadata.rds")
genome <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus
alphabet <- c("A","C","G","T")
contexts <- c(paste0(rep(alphabet, each = 4), alphabet), "NX")
data.table::setDTthreads(1)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Define the tested population before looking at sequence. The index
# identifies the valid-summit table, while row refers to the full peak panel.
atac$panel_index <- seq_len(nrow(atac)) - 1L
sites <- atac[atac$selected, ]
print(table(sites$direction))
print(head(sites[c("row","chrom","center","direction","n_core","n_flank","panel_index")]))

# 2. For a CpG with zero-based cytosine p the two neighboring bases are
# p−1 and p+2. Add one to index the R sequence vector. Unknown bases
# enter NX to keep the total number of sites unchanged.
context_counts <- function(sequence, positions, left, right) {
  bounds <- site_bounds(positions, left, right)
  region <- rep(seq_along(left), bounds$n)
  index <- rep(bounds$left, bounds$n) + base::sequence(bounds$n)
  p <- positions[index]
  stopifnot(all(sequence[p+1L] == charToRaw("C")), all(sequence[p+2L] == charToRaw("G")))
  before <- match(sequence[p], charToRaw("ACGT"))
  after <- match(sequence[p+3], charToRaw("ACGT"))
  code <- (before - 1L) * 4L + after
  code[is.na(code)] <- length(contexts)
  id <- (region - 1L) * length(contexts) + code
  counts <- tabulate(id, nbins = length(left) * length(contexts))
  matrix(counts, ncol = length(contexts), byrow = TRUE, dimnames = list(NULL,contexts))
}

# 3. Evaluate GC on all bases, but context only at common CpGs. For
# coverage, count all reference cytosines of CpGs in the same windows.
describe_chromosome <- function(chr) {
  i <- which(sites$chrom == chr)
  center <- sites$center[i]
  sequence <- genome[[chr]]
  bases <- charToRaw(as.character(sequence))
  reference <- read_sites(chr)
  common <- reference$pos[reference$common]
  region <- function(from, to) {
    left <- center + from
    right <- center + to + 1L
    view <- Biostrings::Views(sequence, start = left + 1L, end = right)
    gc <- rowSums(Biostrings::letterFrequency(view, c("G","C")))
    list(gc = gc, reference = site_bounds(reference$pos, left, right)$n,
         pairs = context_counts(bases, common, left, right))
  }
  core <- region(-200L,200L)
  flank <- Map("+",region(-2000L,-501L),region(501L,2000L))
  stopifnot(all(rowSums(core$pairs) == sites$n_core[i]), all(rowSums(flank$pairs) == sites$n_flank[i]))
  totals <- data.frame(i, gc_core = core$gc / 401, gc_flank = flank$gc / 3000)
  for (name in c("core","flank")) {
    x <- if (name == "core") core else flank
    n <- rowSums(x$pairs)
    totals[[paste0("coverage_",name)]] <- n / x$reference
    totals[[paste0("cpg_",name)]] <- log(x$reference)
    totals[[paste0("sites_",name)]] <- log(n)
    for (context in contexts)
      totals[[paste0("kmer_",name,"_",context)]] <- x$pairs[,context] / n
  }
  # Include one extra base to count a CpG starting at the last core base.
  j <- length(i) %/% 2L + 1L
  example <- sequence[(center[j]-199L):(center[j]+202L)]
  stopifnot(Biostrings::countPattern("CG", example) == core$reference[j],
            sum(Biostrings::letterFrequency(example[1:401], c("G","C"))) == core$gc[j])
  cat(chr,length(i),"sites,",sum(core$pairs),"core and",sum(flank$pairs),"flank CpGs\n")
  totals
}
parts <- parallel::mclapply(unique(sites$chrom),describe_chromosome,mc.cores = workers)
if (!all(vapply(parts,is.data.frame,TRUE))) stop("Inspect the first failed chromosome in parts")
features <- dplyr::bind_rows(parts)
features <- features[order(features$i), ]
stopifnot(identical(features$i, seq_len(nrow(sites))), all(is.finite(as.matrix(features))))
annotated <- data.frame(sites,features[-1],log_distance = log1p(sites$tss_dist))
saveRDS(annotated,file.path(tables,"sequence.rds"))
averages <- aggregate(features[-1],list(direction = sites$direction),mean)
print(averages[1:6])
write_precise(averages,file.path(tables,"sequence_summary.tsv"))
cat("Saved sequence and CpG measurements in", tables, "\n")
