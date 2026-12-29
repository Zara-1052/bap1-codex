# 29_shipman/staged_reads.R
# Local-only extraction and alignment. The optional routes never
# acquire a file. Work only in a fresh run-specific directory.
source("29_normal_reference/local_archive.R")
source("29_shipman/packed_fragments.R")

# ENA stores mates separately. Iterate in blocks of 20,000 complete
# pairs. The stored index is one-based. Keep all bases and quality
# scores. The output header contains the identifier and mate number.
decode_ena <- function(paths,selected,n,destination) {
  inputs <- lapply(paths,gzfile,open="rt")
  on.exit(lapply(inputs,close))
  names <- file.path(destination,paste0("selected",1:2,".fastq"))
  output <- lapply(names,file,open="wt")
  on.exit(lapply(output,close),add=TRUE)
  bases <- pairs <- 0
  for (first in seq.int(1L,n,by=20000L)) {
    ids <- first:min(first+19999L,n)
    use <- selected[ids]
    mates <- lapply(inputs,readLines,n=4L*length(ids))
    stopifnot(all(lengths(mates)==4L*length(ids)))
    header <- seq.int(1L,4L*length(ids),4L)
    read_id <- function(lines) sub("/[12]$","",sub("[[:space:]].*$","",lines[header]))
    id <- read_id(mates[[1L]])
    stopifnot(identical(id[use],read_id(mates[[2L]])[use]))
    for (m in 1:2) {
      lines <- mates[[m]]
      seq <- lines[header+1L]
      qual <- lines[header+3L]
      stopifnot(all(startsWith(id,"@")),all(startsWith(lines[header+2L],"+")),
                all(nchar(seq)==nchar(qual)),all(nchar(seq)>0L))
      bases <- bases+sum(nchar(seq))
      if (any(use)) writeLines(as.vector(rbind(paste0(id[use],"/",m),seq[use],"+",qual[use])),output[[m]])
    }
    pairs <- pairs+sum(use)
  }
  stopifnot(all(vapply(inputs,function(z) length(readLines(z,n=1L)),1L)==0L))
  list(paths=names,bases=bases,pairs=pairs)
}

# For the full-index comparison reassemble the earlier spot order
# from the exact 8 million spot ranges. A single selected set drives
# extraction from both references. Concatenation keeps read order.
decode_parts <- function(path,selected,parts,id,destination) {
  decoded <- list()
  for (j in seq_len(nrow(parts))) {
    p <- parts[j]
    group <- file.path(destination,paste0("range_",p$first))
    dir.create(group)
    result <- decode_staged_pairs(path,p$first,p$last,group,keep=selected,read_name=id)
    stopifnot(p$selected==result$pairs)
    if ("bases" %in% names(p)) stopifnot(result$bases==p$bases,
       identical(fingerprint(result$paths),c(p$sha_mate1,p$sha_mate2)))
    decoded[[j]] <- result
  }
  names <- file.path(destination,paste0("selected",1:2,".fastq"))
  for (mate in 1:2) {
    files <- vapply(decoded,function(z) z$paths[mate],"")
    stopifnot(all(file.append(names[mate],files)))
  }
  list(paths=names,bases=sum(vapply(decoded,"[[",0,"bases")),pairs=sum(vapply(decoded,"[[",0,"pairs")))
}

# The same proper, reciprocal, primary pair rule from 29u03 is used.
# Bowtie2 receives the original pair order with the recorded -s and -u
# offsets where applicable. No quality trimming is applied in this study.
align_spots <- function(inputs,plan,index,bin,decoder) {
  parts <- list()
  for (j in seq_len(nrow(plan))) {
    row <- plan[j]
    pairs <- map_fragment_range(inputs,row$offset,row$all_pairs,index,1L,bin,decoder)
    if ("sha" %in% names(row)) {
      digest <- digest::digest(encode_templates(pairs$fragments),algo="sha256",serialize=FALSE)
      stopifnot(row$sha==digest)
    }
    parts[[j]] <- pairs
  }
  list(fragments=rbindlist(lapply(parts,"[[","fragments")),
       metrics=colSums(do.call(rbind,lapply(parts,"[[","totals"))))
}
