# 53_sequence/section_53f_assembly_agreement.R
# Does a reciprocal mm9 CpG keep both flanks after orientation to mm10?
# Unit: a common mm10 dyad and its two-base reciprocal interval.
# Inputs: 46d mappings, mm9 chromosome archive, 53d scores, 53e word grid.
# Outputs: 53_sequence/agreement/chr*.rds and tables/{cross_assembly.tsv,changed_contexts.tsv.gz}
# Working directory: research/R
# Rscript 53_sequence/section_53f_assembly_agreement.R

source("53_sequence/word_grid.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"downloads/ring_dna/geo/mm9.chromFa.tar.gz")
maps <- "46_ring_dna/maps"
tables <- "53_sequence/tables"
agreement <- "53_sequence/agreement"
dir.create(agreement,recursive=TRUE,showWarnings=FALSE)
reference <- read.delim("46_ring_dna/tables/mm9_checks.tsv")
lengths9 <- read.delim("46_ring_dna/tables/mm9_sites.tsv")
scores <- read_preferences()
stopifnot(digest::digest(file=archive,algo="sha256")==reference$sha256)

# 1. Before matching words, require the central CpG itself in mm9.
# Reverse-complement a known word when the lifted interval was reversed.
check_chromosome <- function(chr,sequence) {
  stopifnot(length(sequence)==lengths9$length[match(chr,lengths9$chrom)])
  mapping <- readRDS(file.path(maps,paste0(chr,".rds")))$reciprocal
  grid <- read_words(chr)
  index <- match(mapping$mm10,grid$pos)
  keep <- !is.na(index)
  i <- index[keep]
  p <- mapping$mm9[keep]
  flipped <- mapping$strand[keep]=="-"
  cg <- sequence[p+1L]==charToRaw("C") & sequence[p+2L]==charToRaw("G")
  code <- word_code(sequence,p)
  reverse <- flipped & code>=0
  code[reverse] <- scores$complement[code[reverse]+1L]
  valid <- cg & code>=0 & grid$codes[i]>=0
  same <- rep(FALSE,length(grid$pos))
  same[i] <- valid & code==grid$codes[i]
  path <- file.path(agreement,paste0(chr,".rds"))
  saveRDS(same,path)
  changed <- which(valid & !same[i])
  detail <- data.frame(chrom=rep(chr,length(changed)),mm10=grid$pos[i[changed]],mm9=p[changed],
           reverse=flipped[changed],word10=scores$words[grid$codes[i[changed]]+1L],
           word9=scores$words[code[changed]+1L])
  summary <- data.frame(chrom=chr,n=length(same),paired=sum(keep),known_dyad=sum(cg),
           flanks_available=sum(valid),match=sum(same),changed=length(changed),
           reverse_match=sum(same[i[flipped]]),sha256=digest::digest(file=path,algo="sha256"))
  print(summary[1:8])
  list(summary=summary,changed=detail)
}

# 2. Stream complete autosomes. Do not break sequences at FASTA line
# boundaries, which could discard precisely the flanks being checked.
read_autosomes <- function(archive) {
  members <- paste0(lengths9$chrom,".fa")
  input <- pipe(paste("tar -xOzf",shQuote(archive),paste(members,collapse=" ")),"r")
  on.exit(close(input))
  records <- chunks <- list()
  chr <- NULL
  repeat {
    lines <- readLines(input,n=150000L,warn=FALSE)
    if (!length(lines)) break
    for (block in split(lines,cumsum(startsWith(lines,">")))) {
      if (startsWith(block[1],">")) {
        if (!is.null(chr)) records[[chr]] <- check_chromosome(chr,do.call(c,chunks))
        chr <- sub(" .*","",substring(block[1],2L))
        stopifnot(chr %in% lengths9$chrom,!chr %in% names(records))
        block <- block[-1]
        chunks <- list()
      }
      if (length(block)) chunks[[length(chunks)+1L]] <- charToRaw(toupper(paste0(block,collapse="")))
    }
  }
  records[[chr]] <- check_chromosome(chr,do.call(c,chunks))
  stopifnot(setequal(names(records),lengths9$chrom))
  records
}
parts <- read_autosomes(archive)
totals <- dplyr::bind_rows(lapply(parts,"[[","summary"))
changed <- dplyr::bind_rows(lapply(parts,"[[","changed"))
print(head(changed))
print(colSums(totals[2:8]))
write_precise(totals,file.path(tables,"cross_assembly.tsv"))
write_precise(changed,file.path(tables,"changed_contexts.tsv.gz"))
cat("Saved reciprocal sequence checks in",agreement,"\n")
