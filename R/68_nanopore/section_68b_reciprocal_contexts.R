# 68_nanopore/section_68b_reciprocal_contexts.R
# Which mm10 CpGs can be compared on their original strand in the mm39 assay?
# Unit: the eight reference bases centered at a measured CpG.
# Inputs: 68a checked UCSC 2bit and chains, 53d/e words and 04a reference.
# Outputs: 68_nanopore/{reference,map}/chr*.rds and tables/{mapping,mm39,mapping_check}.tsv*
# Working directory: research/R
# Rscript 68_nanopore/section_68b_reciprocal_contexts.R

source("68_nanopore/nano_inputs.R")
source("68_nanopore/reference_blocks.R")
source("53_sequence/word_grid.R")
reference <- "68_nanopore/reference"
mapping <- "68_nanopore/map"
for (root in c(reference,mapping)) dir.create(root,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
scores <- read_preferences()
lengths10 <- read.delim("04_reference/tables/sequence.tsv")
sources <- read.delim(file.path(nano_tables,"downloads.tsv"))
files <- c("mm39.2bit","mm10ToMm39.over.chain.gz","mm39ToMm10.over.chain.gz")
paths <- file.path(nano_downloads,files)
for (j in seq_along(paths))
  stopifnot(digest::digest(file=paths[j],algo="sha256")==sources$sha256[match(files[j],sources$name)])
index <- two_bit_index(paths[1])
forward <- chain_blocks(paths[2])
reverse <- chain_blocks(paths[3])
print(head(forward$chr1))

# 1. Build the full mm39 sequence ledger, including contigs that cannot
# enter the autosome-only comparison. Encode the C and G mask separately.
measure_chromosome <- function(chr) {
  dna <- read_two_bit(index,chr)
  base <- dna$bases
  mask <- dna$soft
  stopifnot(all(unique(base) %in% charToRaw("ACGTN")))
  cg <- BiocGenerics::start(Biostrings::matchPattern("CG",Biostrings::DNAString(rawToChar(base))))-1L
  bits <- as.integer(masked_bases(mask,cg,cg+1L))+2L*masked_bases(mask,cg+1L,cg+2L)
  path <- file.path(reference,paste0(chr,".rds"))
  saveRDS(list(cg=cg,bits=bits),path)
  counts <- tabulate(bits+1L,nbins=4L)
  source <- data.frame(chrom=chr,length=length(base),cg=length(cg),visible=counts[1],mask_C=counts[2],
              mask_G=counts[3],mask_both=counts[4],mask_bases=sum(mask$end-mask$start),
              sha256=digest::digest(file=path,algo="sha256"),bytes=file.size(path))
  if (!chr %in% autosomes) return(list(source=source))

  # 2. Require a single block in both directions and the same eight
  # bases in the appropriate orientation. Keep nonmatches in mm10 order
  # with a -1 destination and zero orientation to preserve row identity.
  word <- read_words(chr)
  p <- word$pos
  n10 <- lengths10$length[match(chr,lengths10$chrom)]
  go <- transfer_context(forward[[chr]],p,n10,length(base))
  back <- transfer_context(reverse[[chr]],go$pos,length(base),n10)
  reciprocal <- go$step!=0L & go$step==back$step & p==back$pos
  use <- which(reciprocal & word$codes>=0)
  d <- go$pos[use]
  expected <- word$codes[use]
  invert <- go$step[use]<0
  expected[invert] <- scores$complement[expected[invert]+1L]
  exact <- rep(FALSE,length(p))
  exact[use] <- word_code(base,d)==expected & base[d+1L]==charToRaw("C") & base[d+2L]==charToRaw("G")
  stopifnot(!anyDuplicated(go$pos[exact]))
  visible <- exact & !masked_bases(mask,go$pos,go$pos+2L)
  full_visible <- exact & !masked_bases(mask,go$pos-3L,go$pos+5L)
  stopifnot(all(!full_visible | visible))
  target <- go$pos
  strand <- go$step
  target[!exact] <- -1L
  strand[!exact] <- 0L
  output <- file.path(mapping,paste0(chr,".rds"))
  saveRDS(list(pos10=p,pos39=target,strand=strand,visible=visible,full_visible=full_visible),output)
  info <- data.frame(chrom=chr,n_grid=length(p),forward=sum(go$step!=0),reciprocal=sum(reciprocal),
              unambiguous=length(use),exact=sum(exact),reverse=sum(strand<0),visible=sum(visible),
              full_visible=sum(full_visible),bytes=file.size(output),sha256=digest::digest(file=output,algo="sha256"))

  # 3. Send all reversals, boundary neighbors and 2,000 sampled matches
  # to an independent liftOver check. Use the recorded generator and
  # chromosome seed, preserving the original eligible-vector order.
  np <- reticulate::import("numpy",convert=FALSE)
  rng <- np$random$default_rng(287514L+match(chr,autosomes))
  random <- array_from_file(rng$choice(np$array(which(exact),dtype="int64"),size=2000L,replace=FALSE))
  boundaries <- as.vector(rbind(forward[[chr]]$start,forward[[chr]]$end))
  before <- findInterval(boundaries,p,left.open=TRUE)
  selected <- sort(unique(c(random,which(strand<0),pmax(1L,before),pmin(length(p),before+1L))))
  sample <- selected[exact[selected]]
  probes <- data.frame(chrom=chr,pos10=p[sample],pos39=target[sample],step=strand[sample],
                     word=scores$words[word$codes[sample]+1L],visible=visible[sample])
  cat(chr,length(p),"common,",sum(exact),"matched,",nrow(probes),"probes\n")
  list(source=source,info=info,probes=probes)
}
chromosomes <- names(index$locations)
chromosomes <- c(chromosomes[chromosomes %in% autosomes],setdiff(chromosomes,autosomes))
parts <- parallel::mclapply(chromosomes,measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) {print(chromosomes[bad]);stop(parts[[bad[1]]])}
gather <- function(key) dplyr::bind_rows(lapply(parts,"[[",key))
report <- gather("info")
print(colSums(report[2:9]))
write_precise(gather("source"),file.path(nano_tables,"mm39.tsv"))
write_precise(report,file.path(nano_tables,"mapping.tsv"))
write_precise(gather("probes"),file.path(nano_tables,"mapping_check.tsv.gz"))
cat("Saved both orientation and visibility flags in",mapping,"\n")
