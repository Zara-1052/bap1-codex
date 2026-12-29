# 87_activity_precision/section_87i_ATAC_libraries.R
# Can technical scatter within ATAC dates explain the cross-date disagreement?
# Unit: a log count per ATAC library and region at each measurement position.
# Inputs: 87a and b collections and 81e full and band-specific counts.
# Outputs: 87_activity_precision/measurements/{atac_grid,atac_peaks}.rds
#          and tables/{ATAC_samples,ATAC_example}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87i_ATAC_libraries.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/atac_variation.R")
data.table::setDTthreads(1L)
grid <- read_activity("grid")
peaks <- read_activity("peaks")
meta <- activity_libraries()
assay <- filter(meta,arm=="adult_atac")
print(count(assay,collection,gt))
stopifnot(identical(assay$name,colnames(grid$atac)),all(sort(table(assay$collection))==c(4L,6L)))
write_precise(assay[c("name","collection","gt","lib")],file.path(activity_tables,"ATAC_samples.tsv"))

# 1. The original two-column neighbor calculation failed on the ten
# individual libraries. Keep every column here. Compare the averages
# against the calculation that used the date means first.
neighbor <- neighborhood(grid$atac,grid$sites)
stopifnot(all(neighbor$count==grid$sites$neighbors))
for (cell in grid$blocks) {
  if (cell$label!="nbO") next
  for (gt in c("ctrl","mut")) {
    which <- assay$gt==gt & assay$collection==cell$day
    after <- rowMeans(neighbor$values[,which,drop=FALSE])
    gap <- max(abs(after-cell$values[,gt]))
    if (gap>=1e-9) stop(cell$day," ",gt," neighbor mean discrepancy ",gap)
    cat(cell$day,gt,"maximum aggregation-order difference",gap,"\n")
  }
}
saveRDS(list(O=grid$atac,nbO=neighbor$values),file.path(activity_inputs,"atac_grid.rds"))

# 2. Restore the correct row from the full element ID before
# measuring individual bands. 'c', 'm' and 'e' mean center, middle
# and outer. The unprefixed U, A and O denote whole-peak signals.
mapping <- read_panel_map()
j <- match(peaks$sites$id,mapping$id)
rows <- mapping$row[j]
stopifnot(!anyNA(j),all(rows==peaks$sites$ref),all(peaks$sites$panel=="element"))
codes <- c(full="",core="c",mid="m",outer="e")
variation <- list()
blocks <- peaks$blocks
for (zone in names(codes)) {
  d <- panel_marks(zone)
  stopifnot(all(d$row[j]==rows))
  counts <- d[j, ]
  prefix <- codes[[zone]]
  variation[[paste0(prefix,"O")]] <- log_measurements(counts,assay)
  by_date <- read_chromatin(counts,meta)
  for (b in by_date) {
    if (!b$label %in% c("A","O","U")) next
    b$label <- paste0(prefix,b$label)
    blocks[[block_id(b)]] <- b
  }
}
saveRDS(list(variation=variation,blocks=blocks),file.path(activity_inputs,"atac_peaks.rds"))

# 3. Follow one element across all ATAC libraries. Center each
# library on its genotype and date, preserving the across-band
# covariance before calculating the error in a mean.
one <- data.frame(assay[c("name","gt","collection")],
              as.data.frame(lapply(variation,function(a) a[1, ])),row.names=NULL)
print(one)
write_precise(one,file.path(activity_tables,"ATAC_example.tsv"))
error <- within_collection(assay,variation,names(variation))
print(dim(error$values))
cat(ncol(grid$atac),"libraries in",length(variation),"peak intervals and regional pairs saved in",activity_inputs,"\n")
