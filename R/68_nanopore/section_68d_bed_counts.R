# 68_nanopore/section_68d_bed_counts.R
# How many canonical and modified observations support each site and strand?
# Unit: a positive or negative strand of a CpG in a technical replicate.
# Inputs: 68a files and identity table, 68b reference masks and reciprocal map.
# Outputs: 68_nanopore/<GSM>/chr*.rds and tables/<GSM>_{bed,counts,depth}.tsv
# Working directory: research/R
# Rscript 68_nanopore/section_68d_bed_counts.R

source("68_nanopore/bed_counts.R")
root <- "68_nanopore"
libraries <- read.delim(file.path(nano_tables,"samples.tsv"))
inventory <- read.delim(file.path(nano_tables,"downloads.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
chunk <- 200000L
stopifnot(chunk%%2L==0L,identical(libraries$sample,nano_ids))
for (sample in nano_ids) dir.create(file.path(root,sample),recursive=TRUE,showWarnings=FALSE)

# 1. At one position the h and m rows are the same reads in two
# arrangements. Count a strand once after checking all seven fields.
first <- gzfile(file.path(nano_downloads,libraries$name[1]),"rt")
example <- readLines(first,n=4L)
close(first)
print(example)
print(decode_pairs(example))

# 2. Stream even numbers of lines and accumulate one chromosome at a
# time. Check every contig against mm39, including those with no lab
# comparison. Retain coverage histograms before alignment to mm10.
measure_library <- function(j) {
  label <- libraries[j, ]
  sample <- label$sample
  file <- file.path(nano_downloads,label$name)
  stopifnot(file.size(file)==label$bytes,digest::digest(file=file,algo="sha256")==
            inventory$sha256[match(label$name,inventory$name)])
  stream <- gzfile(file,"rt")
  on.exit(close(stream))
  observations <- mapped <- blocks <- list()
  histogram <- numeric(65535)
  lines <- 0L
  current <- NULL
  repeat {
    text <- readLines(stream,n=chunk,warn=FALSE)
    done <- !length(text)
    if (!done) {
      rows <- decode_pairs(text,lines)
      lines <- lines+length(text)
      runs <- rle(rows$chrom)
      contigs <- runs$values
      ends <- cumsum(runs$lengths)
    } else contigs <- NA_character_
    for (k in seq_along(contigs)) {
      chr <- contigs[k]
      if (length(blocks) && (done || chr!=current)) {
        if (current %in% names(observations)) stop("Repeated block for ",current)
        full <- dplyr::bind_rows(blocks)
        stat <- summarize_bed(full,current)
        histogram <- histogram+stat$histogram
        observations[[current]] <- stat$rows
        # 3. Swap plus and minus only for inverted alignments and
        # populate all seven count fields on the complete lab grid.
        if (current %in% autosomes) {
          mapped[[current]] <- assign_counts(full,current,sample,file.path(root,sample))
          cat(sample,current,nrow(full),"source strands,",mapped[[current]]$both5,
              "lab sites with depth at least five on both strands\n")
        }
        blocks <- list()
      }
      if (done) break
      current <- chr
      begin <- if (k==1L) 1L else ends[k-1L]+1L
      blocks[[length(blocks)+1L]] <- rows[begin:ends[k], ,drop=FALSE]
    }
    if (done) break
  }
  bed <- dplyr::bind_rows(observations)
  counts <- dplyr::bind_rows(mapped)
  stopifnot(setequal(counts$chrom,autosomes),sum(bed$n_strands)==sum(histogram),
            sum(bed$n_strands)*2==lines,sum(bed$valid)==sum(seq_along(histogram)*histogram))
  depth <- which(histogram>0)
  prefix <- file.path(nano_tables,sample)
  write_precise(data.frame(depth,n=histogram[depth]),paste0(prefix,"_depth.tsv"))
  write_precise(bed,paste0(prefix,"_bed.tsv"))
  write_precise(counts,paste0(prefix,"_counts.tsv"))
  data.frame(sample,lines,strands=sum(histogram),mapped=sum(counts$any_strand),
             both5=sum(counts$both5),observed_under_mask=sum(counts$masked_observed))
}
parts <- parallel::mclapply(seq_len(nrow(libraries)),measure_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) {print(libraries$sample[bad]);stop(parts[[bad[1]]])}
summary <- dplyr::bind_rows(parts)
print(summary)
write_precise(summary,file.path(nano_tables,"bed_summary.tsv"))
cat("Saved counts for",nrow(libraries),"technical libraries in",root,"\n")
