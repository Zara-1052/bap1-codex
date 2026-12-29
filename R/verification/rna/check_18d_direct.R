# From research/R in cleave run   Rscript verification/rna/check_18d_direct.R
suppressPackageStartupMessages({library(Rsamtools);library(cigarillo);library(dplyr)})
source("verification/rna/check_table.R")
source("17_introns/paired_alignments.R")
source("18_local_rna/tile_measurements.R")
source("18_local_rna/indexed_reads.R")
v <- "verification/rna"
out <- "18_local_rna/tables"
ref <- "../investigations/local_rna/results"
bam <- function(s) file.path("/data2/rs_256/rnaseq/mouse/aligned",paste0(s,"_Aligned.sortedByCoord.out.bam"))
counts <- read.delim(file.path(out,"counts.tsv.gz"))
chosen <- read.delim(file.path(v,"18d_direct.tsv"))

# Independent flags and reference positions, including clipped reads.
# Parse each distinct CIGAR with a regular expression for this check.
positions <- function(cigar) {
  parts <- regmatches(cigar,gregexpr("[0-9]+[A-Z=]",cigar))[[1]]
  op <- substring(parts,nchar(parts))
  n <- as.integer(sub("[A-Z=]$","",parts))
  left <- c(0L,head(cumsum(n*(op %in% c("M","D","N","=","X"))),-1))
  use <- op %in% c("M","=","X")
  rep(left[use],n[use]) + sequence(n[use]) - 1L
}
read_lengths <- samples <- list()
for (s in c("RNAseqLateCtrl1","RNAseqLateMut3")) {
  raw <- fetch_local(bam(s),chosen,500L,500L)
  flag <- function(mask) bitwAnd(raw$flag,mask) != 0L
  eligible <- which(!flag(4+8+256+512+2048) & flag(1) & xor(flag(64),flag(128)) &
                    raw$mate_chrom == chosen$chrom[raw$site] & raw$NH == 1 & raw$mapq >= 30)
  raw$plus <- (flag(64) & flag(16)) | (flag(128) & !flag(16))
  z <- raw[eligible, ]
  read_lengths[[s]] <- z %>% count(query_length = qwidth,name = "records") %>% mutate(sample = s)
  cigar <- unique(z$cigar)
  offset <- lapply(cigar,positions)
  matched <- offset[match(z$cigar,cigar)]
  within <- vapply(seq_len(nrow(z)),function(i) {
    pos <- matched[[i]]+z$pos[i]-1L-chosen$center[z$site[i]]
    any(pos >= -500 & pos < 500)
  },logical(1))
  hits <- distinct(z[within, ],site,plus,qname)
  expect <- counts[counts$sample == s, ]
  i <- match(chosen$site_id,expect$site_id)
  samples[[s]] <- data.frame(sample = s,site_id = chosen$site_id,
      plus_direct = tabulate(hits$site[hits$plus],nrow(chosen)),
      minus_direct = tabulate(hits$site[!hits$plus],nrow(chosen)),
      plus_expected = expect$plus_core[i],minus_expected = expect$minus_core[i])
}
direct <- bind_rows(samples)
stopifnot(all(direct$plus_direct == direct$plus_expected),all(direct$minus_direct == direct$minus_expected))
cat(nrow(direct),"direct checks,",sum(direct$plus_direct+direct$minus_direct),"fragments\n")
checks <- list()
compare_direct <- function(d,file) {
  readr::write_tsv(d,file.path(v,file),num_threads = 1)
  compare_sheet(file.path(v,file),file.path(ref,file),file)
}
checks$summit <- compare_direct(direct,"summit_direct_check.tsv")
checks$lengths <- compare_direct(bind_rows(read_lengths),"read_lengths.tsv")

# Direct tile check. Fetch the previous base too, to test a junction
# ending or starting at the first base of a central 500 bp tile.
sizes <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai",header = FALSE)
lens <- setNames(sizes[[2]],sizes[[1]])
for (s in c("RNAseqLateCtrl1","RNAseqLateMut1")) {
  x <- readRDS(file.path("18_local_rna/tiles",paste0(s,".rds")))
  tile <- read.delim(file.path(v,paste0("18d_direct_",s,".tsv")))
  tile$center <- tile$start+250L
  tile$site_id <- paste0("w",tile$id)
  raw <- fetch_local(bam(s),tile,251L,250L)
  r <- eligible_local(raw,tile)
  block <- aligned_blocks(r)
  start <- tile$start[r$site[block$read]]
  inside <- block$read[block$start < start+500 & block$end > start]
  splice <- supported_splices(r)
  boundary <- tile$start[r$site[splice$read]]
  endpoint <- function(p) p >= boundary & p < boundary+500
  local <- splice$read[endpoint(splice$left) | endpoint(splice$right)]
  tally <- function(idx) {
    hit <- distinct(r[idx, ],site,qname,plus)
    cbind(tabulate(hit$site[hit$plus],nrow(tile)),tabulate(hit$site[!hit$plus],nrow(tile)))
  }
  n <- tally(inside)
  j <- tally(local)
  b <- array(0L,c(nrow(tile),2L,16L))
  for (chrom in unique(tile$chrom)) {
    idx <- which(tile$chrom == chrom)
    extracted <- summit_reads(bam(s),tile[idx, ],lens[chrom],s)
    b[idx,, ] <- extracted$b[,,13:28]
  }
  id <- tile$id+1L
  observed <- data.frame(sample = s,tile[c("id","chrom","start")],
     n_match = rowSums(n != x$n[id, ]) == 0,j_match = rowSums(j != x$j[id, ]) == 0,
     bp_match = rowSums(b != x$b[id,, ]) == 0,counted_fragments = rowSums(n),
     junction_fragments = rowSums(j),aligned_bp = rowSums(b))
  checks[[s]] <- compare_direct(observed,paste0("tile_check_",s,".tsv"))
  print(colSums(observed[5:10]))
  stopifnot(all(observed$n_match),all(observed$j_match),all(observed$bp_match))
}
write_checks(bind_rows(checks),file.path(v,"18d_direct_checks.tsv"))
