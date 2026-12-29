# 25_ring1b/section_25x3_count_matrices.R
# Which RING1B observations enter each version of the comparison?
# Unit    One peak by library, or Bap1 core versus flanks for that library.
# Inputs  Per-library counts from 25x1 and 25x2.
# Outputs 25_ring1b/tables/ measurements.rds and explicit exclusion tables.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25x3_count_matrices.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
peaks <- peak_locations(out)
libraries <- fread(file.path(out,"libraries.tsv"))
ids <- libraries$id
templates <- setNames(lapply(ids,function(id)
  readRDS(file.path(out,"templates",paste0(id,".rds")))),ids)
direct <- setNames(lapply(ids,function(id)
  readRDS(file.path(out,"direct",paste0(id,".rds")))),ids)
autosomes <- peaks$seqnames %in% paste0("chr",1:19)

# 25x3.1  Keep the core counts separate from the peak-overlap counts ----
# One per-read count is sensitive to the read's own quality. One
# reconstructed template instead uses the minimum of both mates. The
# denominator differs again if identical endpoints are removed.
depth <- rbindlist(lapply(templates,"[[","depth"))
locus <- rbindlist(lapply(templates,"[[","core"))
core_bam <- rbindlist(lapply(direct,"[[","core"))
junction <- rbindlist(lapply(direct,"[[","diagnostic"))
stopifnot(identical(locus$library,libraries$sample),identical(core_bam$library,ids),
          identical(depth$library,ids))
print(depth)
print(junction)
print(locus)
write_precise(depth,file.path(out,"library_totals.tsv"))
write_precise(locus,file.path(out,"deletion_counts.tsv"))
write_precise(core_bam,file.path(out,"direct_core.tsv"))
write_precise(junction,file.path(out,"junctions.tsv"))

# 25x3.2  Check both endpoints and chromosome before binding columns ----
# Every row is an observation, including measured zeros and the
# non-autosomal regions omitted by construction from 20b. Use the
# latter only for replay of the earlier per-template calculation.
peak_matrix <- function(source,field) {
  counts <- vapply(source,function(x) {
    if (!identical(x$counts$peak,peaks$peak)) {
      print(head(setdiff(peaks$peak,x$counts$peak)))
      stop("Peak lists or order disagree")
    }
    as.integer(x$counts[[field]])
  },integer(nrow(peaks)))
  rownames(counts) <- peaks$peak
  counts
}
paired <- list(withdup=peak_matrix(templates,"withdup"),dedup=peak_matrix(templates,"dedup"),
               whole=peak_matrix(templates,"whole"))
bam <- list(frag_all=peak_matrix(direct,"frag_all"),frag_dedup=peak_matrix(direct,"frag_dedup"))
skipped <- peak_matrix(direct,"skipped")
print(peaks[1])
print(cbind(unfiltered=paired$withdup[1,],old_collapse=paired$dedup[1,],
            whole_chromosome=paired$whole[1,],direct=bam$frag_all[1,],direct_unique=bam$frag_dedup[1,]))
stopifnot(!any(paired$withdup[!autosomes,]),!any(paired$whole[!autosomes,]))
cat(sum(!autosomes),"non-autosomal full intervals. Direct retrieval lost",sum(skipped),"fragments.\n")
write_precise(peaks[!autosomes],file.path(out,"outside_autosomes.tsv"))
write_precise(rbindlist(lapply(templates,"[[","boundary")),file.path(out,"cross_group_endpoints.tsv"))
differences <- rbindlist(lapply(ids,function(lib) {
  z <- cbind(peaks[,.(peak,seqnames)],library=lib,paired=paired$withdup[,lib],
             whole=paired$whole[,lib],archived=paired$dedup[,lib],bam=bam$frag_all[,lib],
             bam_unique=bam$frag_dedup[,lib],skipped=skipped[,lib])
  z[paired!=bam | whole!=bam_unique | archived!=whole | skipped>0]
}))
print(differences[,.(different=.N,lost_during_fetch=sum(skipped),
                      changed_by_collapse=sum(archived!=whole)),by=library])
write_precise(differences,file.path(out,"peak_count_differences.tsv.gz"))
saveRDS(list(peaks=peaks,libraries=libraries,depth=depth,core_bam=core_bam,locus=locus,
             bam=bam,paired=paired,autosomes=autosomes,skipped=skipped),
        file.path(out,"measurements.rds"))
cat("Saved count matrices and differences in",out,"\n")
