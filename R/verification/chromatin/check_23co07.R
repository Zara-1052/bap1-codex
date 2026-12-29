# verification/chromatin/check_23co07.R
# Run from research/R with Rscript verification/chromatin/check_23co07.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"
a <- "24_normalization/tables"
b <- file.path(corrections,"24_normalization")
marks <- c("H2AK119ub","H3K27ac","H3K27me3")

# Require exact equality of random indices, unaffected genomic counts,
# retained samples and independent assignment totals. A newly included
# midpoint contributes at the single added base. It can be counted in
# the readable-only definition if and only if that same bin is readable.
overlay <- "92_provenance/tables/overlay"
registry <- fread(file.path(b,"libraries.tsv"),colClasses=list(character="unit"))
independent <- fread(file.path(b,"independent/matrices_checked.tsv"))
stopifnot(nrow(registry)==44L,nrow(independent)==35L,all(independent$different==0L))
print(independent[,.(cells=sum(compared),differences=sum(different)),by=measure])
keys <- fread(file.path(difference,"normalization_peak_support.tsv.gz"))
record <- fread(file.path(difference,"normalization_changed_counts.tsv.gz"))
changed <- record[,.(added=sum(added),readable=sum(added_readable),n=.N),by=.(panel,peak)]
i <- changed[keys,on=.(panel,peak),which=TRUE]
stopifnot(all(is.na(i)==(keys$added==0L)))
hit <- !is.na(i)
stopifnot(all(changed$added[i[hit]]==keys$added[hit]),
          all(changed$readable[i[hit]]==keys$added_readable[hit]),
          all(changed$n[i[hit]]==keys$libraries[hit]))
for (chr in paste0("chr",1:19)) {
  z <- readRDS(file.path(overlay,"labels",paste0(chr,".rds")))
  d <- record[chrom==chr]
  stopifnot(all(d$added_readable==d$added*(z$lab[d$bed_start%/%50L+1L]!=7L)))
}
cat(nrow(record),"altered cells and their readability checked.\n")

# The archived eligibility algorithm contributes to both coordinate
# releases. Verify every 24nb draw, and the support and peak counts
# against the sorted fragment recount in 24nd and the 92o3b labels.
summary <- list()
for (i in seq_len(nrow(registry))) {
  lib <- registry[i]
  file <- file.path("counts",paste0(lib$run,".rds"))
  old <- readRDS(file.path(a,file))
  new <- readRDS(file.path(b,file))
  fields <- setdiff(names(old),"counts")
  for (k in fields) if (!identical(old[[k]],new[[k]])) stop("Difference in ",file," ",k)
  sorted <- readRDS(file.path(b,"independent",file))
  if (lib$system=="adult") {
    cells <- readRDS(file.path(overlay,"counts",paste0(lib$name,".rds")))$cells
    reassembled <- colSums(matrix(cells,nrow=8L,byrow=TRUE)[1:7,,drop=FALSE])
    t <- Reduce(`+`,lapply(new$counts$full,"[[","stats"))
    stopifnot(all(reassembled==t[grep("^n_ov_",names(t))]))
  }
  for (branch in names(old$counts)) {
    previous <- old$counts[[branch]]
    actual <- new$counts[[branch]]
    extra <- readable <- fixed <- 0
    for (chr in names(actual)) {
      x <- previous[[chr]]
      y <- actual[[chr]]
      same <- setdiff(names(x$stats),c("n_far100_nodb",grep("^n_ov_",names(x$stats),value=TRUE)))
      stopifnot(identical(x$stats[same],y$stats[same]),identical(x$kb,y$kb),
                identical(x$hist,y$hist),identical(x$occupied,y$occupied),
                all(y$pk>=x$pk),all(y$pk_readable>=x$pk_readable))
      if (branch=="full") {
        z <- sorted$counts[[chr]]
        stopifnot(all(z$all_mid==y$pk),all(z$readable==y$pk_readable),all(z$kb==y$kb))
      }
      extra <- extra+sum(y$pk-x$pk)
      readable <- readable+sum(y$pk_readable-x$pk_readable)
      fixed <- fixed+length(y$kb)
    }
    suffix <- if (branch=="full") "" else paste0("_ds1p45M_",branch)
    panel_id <- paste0(lib$system,"_",lib$mark,suffix)
    events <- record[name==lib$name & panel==panel_id]
    stopifnot(sum(events$added)==extra,sum(events$added_readable)==readable)
    key <- paste(lib$run,branch)
    summary[[key]] <- data.table(run=lib$run,name=lib$name,panel=panel_id,draw=branch,
       random_indices=length(new$draws[[branch]]$sample),fixed_kb=fixed,added=extra,added_readable=readable)
  }
  cat(lib$run,"all observed widths, samples and draws checked.\n")
}
counts <- rbindlist(summary)
print(counts[,.(libraries=.N,indices=sum(random_indices),kb=sum(fixed_kb),added=sum(added),
                added_readable=sum(added_readable)),by=panel])
write_precise(counts,file.path(evidence,"23co_normalization_counts.tsv"))
draws <- list.files(file.path(b,"independent/fixed_draws"))
stopifnot(length(draws)==12L)
for (file in draws) {
  name <- file.path("independent/fixed_draws",file)
  stopifnot(identical(readRDS(file.path(a,name)),readRDS(file.path(b,name))))
}
cat("All 12 fixed-depth draws also identical.\n")
# The right-edge sensitivity for M9a preserves the full and thinned
# selected windows and none of the estimated offsets move.
decisions <- fread(file.path(difference,"normalization_M9_windows.tsv"))
scales <- fread(file.path(difference,"normalization_M9_scales.tsv"))
print(unique(decisions[,.(chrom,start,old_near,new_near,literal_near)]))
stopifnot(all(decisions$old_used==decisions$new_used & decisions$new_used==decisions$literal_used),
          all(scales$as_read==scales$workbook & scales$workbook==scales$literal))
for (file in list.files(file.path(b,"anchors"))) {
  for (path in c(file.path("anchors",file),file.path("exact",sub("[.]rds$","_anchors.rds",file)))) {
    old <- readRDS(file.path(a,path))
    new <- readRDS(file.path(b,path))
    for (k in setdiff(names(old),c("splits","free10"))) stopifnot(identical(old[[k]],new[[k]]))
    for (k in c("M9a","M9b")) {
      fields <- c("scale","estimates","choices")
      stopifnot(identical(old$splits[[k]][fields],new$splits[[k]][fields]))
    }
    cat(path,"both stable-region rules and all background shapes checked.\n")
  }
}
cat("All 24n count releases, recalculated anchors and draws verified.\n")
