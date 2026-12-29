# Rscript verification/contacts/check_39k.R from research/R
# Use regenerated 02b grids. The earlier direct check of the historical
# HDF5 files is preserved in 39k_sources.tsv and 39k.tsv. Those inputs
# have since been retired. Include every held-out mask and size.
source("verification/contacts/synthesis_contact_checks.R")
source("shared/formats.R")
tests <- list(contact_review("marks_by_library.tsv", c("stage","assay","reference","mask","track")),
   contact_review("marks.tsv", c("stage","assay","reference","mask","quantity")),
   contact_review("ub_by_date.tsv",c("stage","batch")), contact_review("held_mark.tsv",c("stage","held_date","mask")),
   contact_review("held_mark_by_library.tsv",c("stage","held_date","mask","track")))
sources <- fread(file.path(review,"checks/mark_sources.tsv"))
current <- readRDS(file.path(output,"review_mark_signals.rds"))
masks <- readRDS(file.path(output,"held_mark_design.rds"))
stopifnot(identical(sources$track,current$samples$track))
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
rebuilt <- file.path(bins,paste0(sources$track,".h5"))
records <- lapply(file.path(bins,paste0(sources$track,".rds")),readRDS)
stored <- vapply(records,function(x) unname(x$check),"")
origin <- vapply(records,function(x) unname(x$source),"")
actual <- unname(tools::md5sum(rebuilt))
identities <- data.table(track=sources$track,archived_assay=sources$assay_sha256,
                         observed_assay=current$samples$sha256,rebuilt_assay=origin,
                         expected_grid=stored,observed_grid=actual)
if(anyNA(identities)) stop("Check 02b metadata and grid files")
write_precise(identities,"verification/contacts/39k_rebuilt_sources.tsv")
tests$files <- check_columns(list(stored=actual,assay=current$samples$sha256,source=origin),
    list(stored=stored,assay=sources$assay_sha256,source=sources$assay_sha256),"02b source and grid hashes")
# Reconstruct the mean at each of 86,094 windows using NumPy's native
# 500-value sums. This tests aggregation on the same regenerated grids.
pandas <- reticulate::import("pandas",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
h5py <- reticulate::import("h5py",convert=FALSE)
archived <- fread(file.path(review,"data/grid.tsv.gz"))
valid <- which(archived$valid)
stopifnot(identical(valid, current$grid_rows))
d <- archived[valid]
signals <- matrix(NA_real_,nrow(d),nrow(sources),dimnames=list(NULL,sources$track))
for (i in seq_len(nrow(sources))) {
    f <- h5py$File(rebuilt[i],"r")
    for (ch in paste0("chr",1:19)) {
        ids <- which(d$chrom == ch)
        offset <- outer(d$start[ids] %/% 50L,0:499,"+")
        values <- np$take(np$asarray(f[[ch]]),np$array(offset,dtype="int64"))
        signals[ids,i] <- array_from_file(np$mean(values,axis=1L,dtype="float64"))
    }
    f$close()
    tests[[sources$track[i]]] <- check_columns(list(mean = current$signals[,i]),
                   list(mean = signals[,i]),sources$track[i],tolerance = 1e-12)
    cat(sources$track[i], nrow(d),"window means\n")
}
for (key in names(masks$studies)) {
    p <- masks$studies[[key]]
    catalog <- current$samples
    hold <- catalog[track %in% p$held]
    stopifnot(uniqueN(hold$collection) == 1L, !length(intersect(p$selecting,p$held)))
    training <- catalog[stage == hold$stage[1] & mark == "me3" & condition == "ctrl" &
                        collection != hold$collection[1],track]
    stopifnot(identical(training,p$selecting))
    ranks <- pandas$DataFrame(np$array(signals[,training,drop=FALSE]))$rank(axis=0L,pct=TRUE,ascending=FALSE)
    percent <- array_from_file(ranks$mean(axis=1L)$rank(method="first",pct=TRUE)$to_numpy()) * 100
    tests[[key]] <- check_columns(list(top=p$top,other=p$other,rank=p$rank),
        list(top=percent<=.5,other=percent>2.5 & percent<=12,rank=percent),key,tolerance=1e-13)
}
write_comparisons(tests,"39k_rebuilt.tsv")
