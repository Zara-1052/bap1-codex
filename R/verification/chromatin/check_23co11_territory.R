# verification/chromatin/check_23co11_territory.R
# Run from research/R with Rscript verification/chromatin/check_23co11_territory.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Compare every counted cell of the 26k reanalysis. IDs are local to
# each version. Collapse only the changed label, then require exact
# equality of all remaining grouping fields and counts.
a <- "26_background/tables/compartment"
b <- file.path(corrections,"26_background/compartment")
old <- readRDS(file.path(a,"territory.rds"))
new <- readRDS(file.path(b,"territory.rds"))
common <- setdiff(names(old),c("ovl","id","example_start","bins"))
keys <- rbind(old[,..common],new[,..common])
keys[,cell:=.GRP,by=common]
i <- keys$cell[seq_len(nrow(old))]
j <- keys$cell[nrow(old)+seq_len(nrow(new))]
stopifnot(setequal(i,j),identical(old$id,seq_len(nrow(old))),identical(new$id,seq_len(nrow(new))))
old_size <- rowsum(old$bins,i)
new_size <- rowsum(new$bins,j)
stopifnot(identical(old_size,new_size))
cat(nrow(old),"and",nrow(new),"fine cells agree over",nrow(old_size),"common cells.\n")

# The independent 26j masks and the corrected 92o3 overlay agree
# location by location, including all unreadable intervals.
report <- list()
for (chr in paste0("chr",1:19)) {
  path <- file.path("labels",paste0(chr,".rds"))
  initial <- readRDS(file.path(a,path))
  corrected <- readRDS(file.path(b,path))
  observed <- readRDS(file.path("92_provenance/tables/overlay",path))
  stopifnot(length(initial)==length(corrected),length(corrected)==length(observed$ovl),
        all(i[initial]==j[corrected]),all(old$ovl[initial]==observed$historical),
        all(new$ovl[corrected]==observed$ovl))
  report[[chr]] <- data.table(chrom=chr,bins=length(initial),
              changed=sum(old$ovl[initial]!=new$ovl[corrected]))
}
bins <- rbindlist(report)
print(bins[,.(bins=sum(bins),changed=sum(changed))])
write_precise(bins,file.path(evidence,"23co_compartment_labels.tsv"))

# Recombine each fragment table on the common cells. Changes in exact
# active midpoint status enter the diagnostic totals independently.
files <- list.files(file.path(b,"counts"))
compared <- list()
for (file in files) {
  x <- readRDS(file.path(a,"counts",file))
  y <- readRDS(file.path(b,"counts",file))
  fixed <- setdiff(names(x$depth),c("first_cell","ex_none","ex_up","ex_down","ex_invariant"))
  stopifnot(identical(x$library,y$library),identical(x$depth[,..fixed],y$depth[,..fixed]))
  orig <- rowsum(x$counts,i)
  after <- rowsum(y$counts,j)
  if (!identical(orig,after)) {
    key <- which(orig!=after,arr.ind=TRUE)[1,]
    print(keys[cell==key[1L]][1])
    stop("Common counts differ in ",file)
  }
  compared[[file]] <- data.table(library=x$library$library,route=colnames(orig),cells=nrow(orig),
                       fragments=colSums(orig),changed=colSums(orig!=after))
}
counts <- rbindlist(compared)
print(counts[,.(libraries=.N,cells=sum(cells),fragments=sum(fragments),differences=sum(changed)),by=route])
write_precise(counts,file.path(evidence,"23co_compartment_counts.tsv"))
cat(length(files),"library tables checked across every route, chromosome and retained cell.\n")
