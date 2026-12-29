# 53_sequence/section_53e_flanks.R
# Which measured CpGs have an interpretable biochemical context?
# Unit: a common CpG in the 16 evoC pools, oriented by its plus-strand C.
# Inputs: 01b/c coordinates and integer calls, 04a mm10 hashes, 45a tiles, 53d word scores.
# Outputs: 53_sequence/grid/chr*.rds and tables/{grid.tsv,flank_probes.tsv.gz}
# Working directory: research/R
# Rscript 53_sequence/section_53e_flanks.R

source("53_sequence/word_grid.R")
source("shared/precision.R")
tables <- "53_sequence/tables"
grid <- "53_sequence/grid"
dir.create(grid,recursive=TRUE,showWarnings=FALSE)
shift <- 21L
chromosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- dna_pools()
scores <- read_preferences()
reference <- read.delim("04_reference/tables/sequence.tsv")
tile_counts <- read.delim("45_acquisition/tables/tiles.tsv")

# 1. Compare the real context and the control 21 bp downstream.
# For the control retain the downstream flanks, insert a central CG,
# and separately flag centers that really were CpGs.
index_chromosome <- function(chr) {
  d <- common_dyads(chr,pools)
  pos <- d$pos
  sequence <- reference_bytes(chr)
  digest <- paste0(openssl::sha256(sequence))
  stopifnot(digest==reference$sha_full[match(chr,reference$chrom)],
            all(sequence[pos+1L]==charToRaw("C")),all(sequence[pos+2L]==charToRaw("G")))
  codes <- word_code(sequence,pos)
  shifted <- word_code(sequence,pos+shift)
  inside <- pos+shift+1L<length(sequence)
  cg_at_shift <- rep(FALSE,length(pos))
  p <- pos[inside]+shift
  cg_at_shift[inside] <- sequence[p+1L]==charToRaw("C") & sequence[p+2L]==charToRaw("G")
  grid_data <- list(pos=pos,codes=codes,shifted=shifted,cg_at_shift=cg_at_shift)
  path <- file.path(grid,paste0(chr,".rds"))
  saveRDS(grid_data,path)

  # 2. Reuse the original draw engine for the string check only. Check
  # both ends and explicit missing flanks even if none were sampled.
  np <- reticulate::import("numpy",convert=FALSE)
  rng <- np$random$default_rng(3892L)
  index <- array_from_file(rng$integers(length(pos),size=min(160L,length(pos))))+1L
  check <- check_flanks(sequence,pos,codes,scores$words,index)
  other <- check_flanks(sequence,pos+shift,shifted,scores$words,index)
  probe <- data.frame(chrom=chr,index=sort(union(check,other)))
  probe$pos <- pos[probe$index]
  probe$measured <- scores$words[ifelse(codes[probe$index]<0L,NA,codes[probe$index]+1L)]
  probe$control <- scores$words[ifelse(shifted[probe$index]<0L,NA,shifted[probe$index]+1L)]

  # 3. A primary window must be clean with at least five measured
  # CpGs. The sequence study does not require 4 kb clearance here.
  tiles <- read_500(chr)
  row <- match(pos %/% 500L*500L,tiles$start)
  primary <- tiles$clean[row] & tiles$n[row]>=5L
  stopifnot(!anyNA(row),sum(primary)==tile_counts$n_primary[match(chr,tile_counts$chrom)])
  valid <- primary & codes>=0
  word <- codes[valid]+1L
  enough <- Reduce(pmin,as.list(as.data.frame(d$depth)))>=5L
  result <- data.frame(chrom=chr,total=length(pos),ambiguous=sum(codes<0),primary=sum(primary),
          primary_unavailable=sum(primary & codes<0),shift_unavailable=sum(primary & shifted<0),
          palindromic=sum(codes[valid]==scores$complement[word]),limited=sum(scores$risk[word]),
          extra_CG=sum(scores$profiles["primary",word,"extra_cg"]>0),observed_contexts=length(unique(word)),
          primary_5depth=sum(valid & enough),bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256"))
  cat(chr,length(pos),"CpGs and",sum(valid),"usable within primary windows\n")
  list(summary=result,probe=probe)
}
pieces <- parallel::mclapply(chromosomes,index_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(pieces[[bad[1]]])
counts <- dplyr::bind_rows(lapply(pieces,"[[","summary"))
probes <- dplyr::bind_rows(lapply(pieces,"[[","probe"))
print(head(probes))
print(colSums(counts[2:11]))
write_precise(counts,file.path(tables,"grid.tsv"))
write_precise(probes,file.path(tables,"flank_probes.tsv.gz"))
cat("Saved",sum(counts$total),"indexed dyads in",grid,"\n")
