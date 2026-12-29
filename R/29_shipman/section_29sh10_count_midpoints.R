# 29_shipman/section_29sh10_count_midpoints.R
# Do repeated endpoints or low mapping quality account for the intergenic profiles?
# Unit    one mapped paired template and one 10 kb bin under a stated filter
# Inputs  29sh03 valid grid and all nine 29sh08 endpoint tables
# Outputs template decisions, bin counts, old six-run quality table and matched-reference totals
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh10_count_midpoints.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
panel <- readRDS(file.path(out,"deposited.rds"))
grid <- panel$grid
measurements <- fread(file.path(out,"mappings.tsv"))
grid_size <- grid[,.N,by=chrom]
grid_size[,offset:=cumsum(N)-N]
width <- 10000L
folder <- file.path(out,"assignments")
dir.create(folder,showWarnings=FALSE)

# 29sh10.1  Count the left central base of each proper template ----
# Within equal chromosome, start and span, keep the highest MAPQ.
# Sorting row numbers last breaks any residual tie in favor of the
# last input row, matching the earlier ordering. For even spans this
# study uses the other central base from the adult 24n study.
assign_pairs <- function(pairs) {
  pairs[,record:=.I]
  setorder(pairs,ch,left,span,mapq,record)
  pairs[,duplicate:=duplicated(pairs,by=c("ch","left","span"),fromLast=TRUE)]
  setorder(pairs,record)
  pairs[,midpoint:=left+(span-1L)%/%2L]
  pairs[,local:=midpoint%/%width]
  pairs[,complete:=local<grid_size$N[ch]]
  pairs[,row0:=ifelse(complete,grid_size$offset[ch]+local,NA_integer_)]
  pairs[,eligible:=complete & grid$valid[row0+1L]]
  pairs[,proper:=TRUE]
  pairs[,mq3:=mapq>=3L]
  pairs[,mq30:=mapq>=30L]
  pairs[,dedup:=mq30 & !duplicate]
  use <- which(pairs$complete)
  index <- pairs$row0[use]+1L
  stopifnot(all(grid$chrom[index]==paste0("chr",pairs$ch[use])),
    all(grid$start[index]<=pairs$midpoint[use] & grid$end[index]>pairs$midpoint[use]))
  pairs
}
first <- assign_pairs(readRDS(file.path(out,"fragments/hard_SRR26115384.rds")))
print(first[1:4,.(ch,left,span,mapq,midpoint,local,row0,mq3,mq30,dedup,eligible)])
print(first[,.(n=.N),by=.(mq30,duplicate,eligible)])

# 29sh10.2  Retain empty bins and terminal exclusions ----
# 'selected' precedes the requirement that a bin be complete. 'eligible'
# also requires all 30 deposited signals and the 29sh02 masks. Different
# filtering rules never share a count column.
records <- profiles <- list()
for (i in seq_len(nrow(measurements))) {
  row <- measurements[i]
  id <- paste(row$reference,row$accession,sep="_")
  pairs <- assign_pairs(readRDS(file.path(out,"fragments",paste0(id,".rds"))))
  stopifnot(nrow(pairs)==row$autosomes,sum(pairs$mq30)==row$mapq30)
  decisions <- pairs[,.(record,midpoint,row0,eligible,duplicate,proper,mq3,mq30,dedup)]
  saveRDS(decisions,file.path(folder,paste0(id,".rds")))
  for (rule in c("proper","mq3","mq30","dedup")) {
    selected <- pairs[[rule]]
    measured <- tabulate(pairs$row0[selected & pairs$complete]+1L,nbins=nrow(grid))
    if (sum(measured[grid$valid])!=sum(selected & pairs$eligible)) stop("Eligibility mismatch ",id," ",rule)
    label <- paste(row$reference,rule,row$mark,row$rep,sep="_")
    profiles[[label]] <- measured
    records[[label]] <- row[,.(run=accession,mark,rep,method=rule,auto=nrow(pairs),
                     selected=sum(selected),placed=sum(measured),eligible=sum(measured[grid$valid]),
                     reference,gsm)]
  }
  cat(id,nrow(pairs),"autosomal pairs,",sum(pairs$duplicate),"repeated endpoints\n")
}
counts <- do.call(cbind,profiles)
qc <- rbindlist(records)
print(qc[method=="mq3"])
saveRDS(counts,file.path(out,"sampled.rds"))
write_precise(qc,file.path(out,"mapping_filters.tsv"))
subset <- qc[method!="proper",!"gsm"]
initial <- qc[method!="proper" & reference=="hard",
   .(gsm,accession=run,mark,rep,definition=method,autosomal_pairs=auto,used=selected,
     full_bins=placed,unmasked=eligible)]
write_precise(subset,file.path(out,"shipman_subset_counts.tsv"))
write_precise(initial,file.path(out,"shipman_read_quality.tsv"))
cat("Saved the grid with",ncol(counts),"separate fragment count vectors in",out,"\n")
