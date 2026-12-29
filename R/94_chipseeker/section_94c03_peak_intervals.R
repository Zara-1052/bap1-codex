# 94_chipseeker/section_94c03_peak_intervals.R
# Which observations are preserved when we move an annotation window?
# Unit    A tested peak under a specified one-based, closed geometry.
# Inputs  94c01 generation A tests and 94c02 generation B assignments.
# Outputs 94_chipseeker/regions/*.rds and tables/{region_sets,clipped_intervals}.tsv.
# From research/R run
# Rscript 94_chipseeker/section_94c03_peak_intervals.R

source("94_chipseeker/annotation_files.R")
sheets <- readRDS(file.path(table_dir,"summit_flags.rds"))
radius <- 200L
example <- "adult_ATAC"

# 1. Replace only a non-401 bp summit or a center outside the
# measured peak. An observed window crossing the edges of a narrow
# peak can be entirely valid. The replacement is a midpoint proxy,
# not an estimate of where the original reads reached their maximum.
locate <- function(d,geometry) {
  mid <- (d$Peak_Start+d$Peak_End)%/%2L
  use_mid <- d$replace_window
  switch(geometry,
    lab_summit=data.frame(chr=d$seqnames,start=d$start,end=d$end),
    summit_1to1=data.frame(chr=d$Peak_Chr,start=ifelse(use_mid,mid-radius,d$start),
                           end=ifelse(use_mid,mid+radius,d$end)),
    midpoint401=data.frame(chr=d$Peak_Chr,start=mid-radius,end=mid+radius),
    fullpeak=data.frame(chr=d$Peak_Chr,start=d$Peak_Start,end=d$Peak_End))
}
atac <- sheets[[example]]
corrected <- locate(atac,"summit_1to1")
print(head(data.frame(atac[atac$replace_window,c("row","start","end","Peak_Start","Peak_End")],
                      corrected[atac$replace_window,])))

# 2. Preserve the original zero-based row within each report and a
# one-based global identifier across all 36 sets. Keep short contigs
# in the annotation run. The first-base clip affects chromosome M only.
summary <- clipped <- list()
offset <- 0L
for (generation in c("B","A")) {
  labels <- if (generation=="B") later else names(prior)
  modes <- if (generation=="B") regions else "window401"
  for (label in labels) {
    d <- if (generation=="B") sheets[[label]] else read_assay("A",label)
    if (generation=="A") {
      d$annotation <- NA_character_
      d$peak_width <- d$width
      d$replace_window <- FALSE
    }
    for (geometry in modes) {
      positions <- if (generation=="B") locate(d,geometry) else
              data.frame(chr=d$seqnames,start=d$start,end=d$end)
      x <- data.frame(gen=generation,label,row=d$row,cls=d$cls,Fold=d$Fold,FDR=d$FDR,
          peak_width=d$peak_width,lab_annotation=d$annotation,geometry,positions,
          replaced=as.integer(geometry=="summit_1to1" & d$replace_window),
          uid=offset+seq_len(nrow(d)))
      if (any(x$end<x$start)) {print(head(x[x$end<x$start,]));stop("Invalid bounds")}
      id <- paste(generation,label,geometry,sep="_")
      low <- x$start<1L
      if (any(low)) clipped[[id]] <- x[low,]
      x$start[low] <- 1L
      stopifnot(all(x$start>=1L & x$end>=x$start),!anyDuplicated(x$uid))
      summary[[id]] <- data.frame(id,gen=generation,label,geometry,n=nrow(x),
                first=min(x$uid),last=max(x$uid),clipped=sum(low),replaced=sum(x$replaced))
      saveRDS(x,file.path(region_dir,paste0(id,".rds")))
      offset <- offset+nrow(x)
    }
  }
}
manifest <- do.call(rbind,summary)
changed <- do.call(rbind,clipped)
print(changed[c("gen","label","row","geometry","chr","start","end")])
print(subset(manifest,geometry=="summit_1to1"))
write_precise(manifest,file.path(table_dir,"region_sets.tsv"))
write_precise(changed,file.path(table_dir,"clipped_intervals.tsv"))
cat("Saved",offset,"interval assignments in",region_dir,"\n")
