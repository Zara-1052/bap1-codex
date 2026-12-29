# 69_strand_index/section_69a_cpg_words.R
# Can a converted 40-base read identify a particular mouse CpG strand?
# Unit: a directional autosomal 40-mer around a zero-based CpG.
# Inputs: 04a major FASTA and index (or retained mm10.fa), 01b sites.
# Outputs: 69_strand_index/candidates/chr*.rds, tables/cpg_words.tsv.
# Working directory: research/R
# Rscript 69_strand_index/section_69a_cpg_words.R

source("shared/precision.R")
source("69_strand_index/converted_words.R")
root <- "69_strand_index"
tables <- file.path(root,"tables")
folder <- file.path(root,"candidates")
for (d in c(folder,tables)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
genome <- read.delim("04_reference/tables/sequence.tsv")
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
cat("Using",fasta,"\n")

# 1. Follow the first complete dyad on chr19 through the two
# orientations. An unmethylated C and a T will be indistinguishable
# in this lookup. Keep the original bases for testing the center later.
example <- read_mm10_bytes(fasta,"chr19")
pos <- readRDS("01_measurements/sites/chr19.rds")$pos
p <- pos[pos>=19L][1]
word <- example[(p-18L):(p+21L)]
print(rawToChar(word))
print(converted_pair(digits40(word),20L))
print(converted_pair(digits40(word,TRUE),20L,TRUE))

# 2. Re-find CpGs before requiring a complete 19 bp flank at each
# end. No assay coverage filter belongs in this reference calculation.
# Check the site map and full sequence against 01b and 04a first.
find_targets <- function(chr) {
  seq <- read_mm10_bytes(fasta,chr)
  hash <- paste0(openssl::sha256(seq))
  row <- genome[genome$chrom==chr, ]
  stopifnot(row$sha_full==hash,length(seq)==row$length)
  center <- as.integer(gregexpr("CG",rawToChar(seq),fixed=TRUE,useBytes=TRUE)[[1]])
  pos <- readRDS(file.path("01_measurements/sites",paste0(chr,".rds")))$pos
  stopifnot(identical(as.integer(pos),center-1L))
  internal <- center[center>19L & center+20L<=length(seq)]
  by_strand <- lapply(0:1,function(reverse) {
    digits <- digits40(seq,reverse==1L)
    keys <- converted_pair(digits,internal,reverse==1L)
    use <- complete.cases(keys)
    data.table::data.table(left=keys$left[use],right=keys$right[use],
                   chrom=match(chr,autosomes),pos0=internal[use]-1L,strand=reverse)
  })
  out <- data.table::rbindlist(by_strand)
  stopifnot(nrow(by_strand[[1]])==nrow(by_strand[[2]]))
  saveRDS(out,file.path(folder,paste0(chr,".rds")),compress=FALSE)
  cat(chr,length(center),"CpGs,",nrow(out),"eligible oriented candidates\n")
  data.frame(chrom=chr,bases=length(seq),sha256=hash,dyads=length(center),
             edge=length(center)-length(internal),ambiguous=length(internal)-nrow(out)/2,candidates=nrow(out))
}
by_chrom <- parallel::mclapply(autosomes,find_targets,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chrom,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chrom[[bad[1]]])
sizes <- do.call(rbind,by_chrom)
print(colSums(sizes[c("dyads","edge","ambiguous","candidates")]))
write_precise(sizes,file.path(tables,"cpg_words.tsv"))
cat("Saved all oriented autosomal CpGs before the uniqueness test in",folder,"\n")
