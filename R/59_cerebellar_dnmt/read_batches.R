# 59_cerebellar_dnmt/read_batches.R
# The two mate streams must be synchronized. Only the seen fragment
# endpoints persist between batches. Search all contigs in each batch,
# even where the final CG summary uses just the autosomes.
source("59_cerebellar_dnmt/converted_fragments.R")
mate_paths <- function(root,run) file.path(root,paste0(run,"_",1:2,".fastq.gz"))
write_mates <- function(root,pairs,run) {
  for (mate in 1:2) {
    file <- gzfile(mate_paths(root,run)[mate],"wt")
    read <- pairs[[paste0("r",mate)]]
    quality <- pairs[[paste0("q",mate)]]
    writeLines(as.vector(rbind(pairs$id,read,"+",quality)),file)
    close(file)
  }
}
place_batch <- function(queries,reference,template=NULL) {
  # In a block without a usable seed no pair can pass.
  if (!length(queries)) return(data.frame(key=character(),chrom=character(),strand=integer(),
                                    hits=integer(),start=integer(),length=integer()))
  if (!is.null(template)) return(contig_seeds(queries,Biostrings::DNAString(template),"chr1"))
  catalog <- read.delim(paste0(reference,".fai"),header=FALSE)
  locations <- lapply(seq_len(nrow(catalog)),function(i) {
    chromosome <- catalog$V1[i]
    dna <- full_contig(reference,chromosome,catalog$V2[i])
    contig_seeds(queries,dna,chromosome)
  })
  dplyr::bind_rows(locations)
}
# Separate read and call files. The original FASTQ record number
# stays the fragment identifier even when a preceding pair failed.
read_pair_batches <- function(paths,run,block,reference=mm10_complete,template=NULL) {
  first <- gzfile(paths[1],"rt")
  second <- gzfile(paths[2],"rt")
  on.exit({close(first);close(second)})
  seen <- new.env(parent=emptyenv())
  calls <- summaries <- list()
  offset <- 0L
  repeat {
    a <- readLines(first,n=4L*block)
    b <- readLines(second,n=4L*block)
    stopifnot(length(a)==length(b))
    if (!length(a)) break
    pairs <- pair_reads(parse_mate(a),parse_mate(b),run,offset)
    seeds <- pair_seeds(pairs)
    hits <- place_batch(unique(na.omit(c(seeds$first,seeds$second))),reference,template)
    at <- seed_pairs(pairs,seeds,hits)
    # Call smaller groups against the shared endpoint history to
    # bound memory for the underlying alignment strings.
    for (i in split(seq_len(nrow(at)),(seq_len(nrow(at))-1L)%/%2000L)) {
      result <- call_fragments(pairs[i,],at[i,],fasta=reference,template=template,seen=seen)
      calls[[length(calls)+1L]] <- result$calls
      summaries[[length(summaries)+1L]] <- result$counts
    }
    offset <- offset+nrow(pairs)
    cat(run,offset,"pairs inspected\n")
  }
  totals <- dplyr::bind_rows(summaries)
  combined <- stats::aggregate(totals[setdiff(names(totals),c("run","filter"))],
                         totals[c("run","filter")],sum)
  records <- dplyr::bind_rows(calls)
  stopifnot(sum(combined$fragments)==combined$distinct[1],
            all(combined$pairs==offset),sum(combined$cg)==nrow(records))
  list(counts=combined,calls=records)
}
