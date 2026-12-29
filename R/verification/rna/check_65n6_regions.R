# From research/R on EC2 in mariner_env run   Rscript verification/rna/check_65n6_regions.R
# Verify all six fields in input order, the sorted one-base summit exports,
# and both ends of each revised label using independent direct coverage slices.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
out <- "65_histones/03_adult/tables/developmental"
lab <- file.path(Sys.getenv("LAB_1","/data/rs_256"),"workdir/seacr.aug12.all.frag")
summary <- fread(file.path(out,"merge_runs.tsv"))
calls <- fread(file.path(out,"high_regions.tsv.gz"))
changes <- fread(file.path(out,"tied_summits.tsv"))
diagnostic <- "verification/rna"
first_code <- readLines("/home/ubuntu/cutruntools/SEACR_1.1.sh",warn = FALSE)
summit_code <- readLines("/home/ubuntu/cutruntools/get_summits_seacr.py",warn = FALSE)
stopifnot(any(grepl('coord=t[1]"-"}u[2]',first_code,fixed = TRUE)),
          any(grepl("t2 = t1",summit_code,fixed = TRUE)),
          any(grepl("mid = (t1+t2)/2",summit_code,fixed = TRUE)))

# A coverage slice can contain low blocks omitted by SEACR. Rescore those
# independently. The area used in the printed BED sums only retained blocks.
verify_one <- function(id) {
  stem <- file.path(lab,paste0(id,"_aligned_reads_treat"))
  original <- fread(paste0(stem,".stringent.bed"),header = FALSE,
                    col.names = c("chrom","start","end","auc","height","coordinate"))
  expected <- fread(paste0(stem,".stringent.sort.summits.bed"),header = FALSE,
                    col.names = c("chrom","start","end"))
  new <- calls[library == id]
  stopifnot(nrow(new) == nrow(original),nrow(expected) == nrow(new))
  errors <- new$chrom != original$chrom | new$start != original$start | new$end != original$end |
            new$auc != original$auc | new$height != original$height | new$original != original$coordinate
  if (any(errors)) {
    i <- which(errors)[1L]
    print(original[i])
    print(new[i])
    stop("Mismatch in frozen SEACR BED ",id)
  }
  before <- ifelse(endsWith(new$original,"-"),new$rs,(new$rs+new$re)%/%2L)
  projected <- data.table(chrom = new$chrom,start = before,end = before+1)
  setorder(projected,chrom,start,end)
  setorder(expected,chrom,start,end)
  stopifnot(all(projected == expected))
  inspected <- changes[library == id]
  stopifnot(setequal(inspected$group,new$group[endsWith(original$coordinate,"-")]),
            all(new$fixed[new$ties == 1L] == new$original[new$ties == 1L]))
  bed <- fread(paste0(stem,"_integer.bdg"),header = FALSE,
               col.names = c("chrom","start","end","depth"))
  by_chr <- split(seq_len(nrow(bed)),factor(bed$chrom,levels = unique(bed$chrom)))
  cutoff <- summary$threshold[match(id,summary$library)]
  trace <- list()
  for (chromosome in unique(inspected$chrom)) {
    source <- bed[by_chr[[chromosome]]]
    peaks <- inspected[chrom == chromosome]
    i <- findInterval(peaks$start,source$start)
    j <- findInterval(peaks$end,source$end)
    stopifnot(all(source$start[i] == peaks$start),all(source$end[j] == peaks$end))
    for (k in seq_len(nrow(peaks))) {
      d <- source[seq.int(i[k],j[k])]
      r <- c(1L,which(head(d$end,-1L) != tail(d$start,-1L))+1L)
      cluster <- findInterval(seq_len(nrow(d)),r)
      masses <- rowsum((d$end-d$start)*d$depth,cluster)[,1]
      retained <- masses[cluster] > cutoff
      top <- max(d$depth[retained])
      best <- which(retained & d$depth == top)
      begin <- d$start[min(best)]
      last <- d$end[max(best)]
      left <- floor((begin+last)/2)
      pileup <- sum(d$depth[d$start <= left & d$end > left])
      row <- peaks[k]
      stopifnot(sum(masses[masses > cutoff]) == row$auc,top == row$height,
                length(unique(cluster[best])) == row$ties,
                begin == row$rs,last == row$re,row$before == begin,row$after == left,
                pileup == row$restored_height,
                row$fixed == paste0(row$chrom,":",begin,"-",last))
      trace[[length(trace)+1L]] <- data.frame(library = id,chrom = chromosome,start = row$start,
        first = begin,last,peak = top,new_summit = left,new_depth = pileup)
    }
  }
  cat(id,nrow(new),"six-column records and summits,",length(trace),"tied labels\n")
  list(trace = rbindlist(trace),result = data.frame(library = id,n = nrow(new),
        fields_checked = 6L*nrow(new),summits = nrow(expected),ties = length(trace),mismatch = 0L))
}
checks <- lapply(summary$library,verify_one)
fwrite(rbindlist(lapply(checks,"[[","trace")),file.path(diagnostic,"65n7.tsv"),sep = "\t")
fwrite(rbindlist(lapply(checks,"[[","result")),file.path(diagnostic,"65n6.tsv"),sep = "\t")
