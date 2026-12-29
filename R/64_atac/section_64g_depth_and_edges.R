# 64_atac/section_64g_depth_and_edges.R
# Which denominator and left edge does each adult ATAC count represent?
# Unit    A library or a region and its corrected BED membership.
# Inputs  64a identities, 64d outer fragments, 64e MACS2 headers, 64f alignment assignments.
# Outputs 64_atac/tables/{libsizes,identity_counts,macs_identity,read_qc,edge_effects}.tsv,
#         alignment_matrices.rds and changed_edges.tsv.gz.
# From research/R run   Rscript 64_atac/section_64g_depth_and_edges.R

source("shared/precision.R")
out <- "64_atac/tables"
input <- Sys.getenv("ATAC_READ_OUTPUT","64_atac/alignments")
samples <- read.delim(file.path(out,"libraries.tsv"))
macs <- read.delim(file.path(out,"peak_files.tsv"))
saf <- read.delim(file.path(out,"fullpeak.saf"))
data.table::setDTthreads(1L)
paths <- file.path(input,paste0(samples$library,".rds"))
if (!all(file.exists(paths))) stop("Missing 64f measurements for ",samples$library[!file.exists(paths)][1])
records <- setNames(lapply(paths,readRDS),samples$library)
for (id in names(records)) {
  r <- records[[id]]
  stopifnot(identical(r$library,id),identical(r$keys,saf$GeneID))
}

# 1. A library size based on all mapped records can differ from one
# based on proper pairs. The reported fragment denominator divides
# the number of reads reaching MAPQ 15 by two, retaining chrM.
measurements <- as.data.frame(do.call(rbind,lapply(records,"[[","depth")))
depth <- data.frame(samples[c("library","bam")],measurements,row.names=NULL)
sizes <- depth[c("library","bam","reads_q15_all","reads_q15_chrM","reads_q15_chrX",
                 "reads_q15_chrY","reads_q15_proper_all")]
write_precise(sizes,file.path(out,"libsizes.tsv"))
qc <- data.frame(library=samples$library,do.call(rbind,lapply(records,"[[","qc")))
qc$mapped <- measurements$mapped
qc$chrM_mapped <- measurements$chrM_mapped
qc$not_proper_pct <- 100*(1-sizes$reads_q15_proper_all/sizes$reads_q15_all)
write_precise(qc,file.path(out,"read_qc.tsv"))
print(qc[c("library","input_pairs","not_proper_pct")])

# 2. The first collection has surviving MACS2 headers. Compare
# proper, nonsecondary read-one counts on all chromosomes. A match
# supports file identity but does not verify every alignment.
j <- match(paste0("ATAC",macs$SampleID[macs$xls_present]),depth$library)
identity <- depth[j,c("library","proper_read1_all","proper_read1_q15")]
write_precise(identity,file.path(out,"identity_counts.tsv"))
identity$macs <- macs$xls_total_fragments[macs$xls_present]
identity$delta <- identity$proper_read1_all-identity$macs
identity$percent <- 100*identity$delta/identity$macs
print(identity)
write_precise(identity,file.path(out,"macs_identity.tsv"))

# 3. Each matrix retains all rows in the same order. Use the bare
# BED start to reproduce the full-width lab interval, and start + 1
# in SAF to represent the intended BED interval in a one-based tool.
measure <- function(name) {
  x <- do.call(cbind,lapply(records,function(r) r$counts[,name]))
  rownames(x) <- saf$GeneID
  x
}
matrices <- setNames(lapply(colnames(records[[1]]$counts),measure),colnames(records[[1]]$counts))
saveRDS(matrices,file.path(out,"alignment_matrices.rds"))

# 4. Count loss of assignments under the correction. Include the
# independent full-fragment method on its own autosomal universe.
read_outer <- function(name) {
  d <- read.delim(file.path(out,paste0("counts_",name,"_q15.tsv.gz")))
  m <- as.matrix(d[samples$library])
  rownames(m) <- paste0("r",d$rid)
  m
}
before <- list(reads=matrices$reads,pairs=matrices$frags,outer=read_outer("fullpeak"))
after <- list(reads=matrices$bed_reads,pairs=matrices$bed_frags,outer=read_outer("bed_full"))
loss <- counts <- list()
for (unit in names(before)) {
  x <- before[[unit]]
  y <- after[[unit]]
  stopifnot(identical(dimnames(x),dimnames(y)),all(y<=x))
  gap <- x-y
  counts[[unit]] <- data.frame(unit,library=colnames(x),original=colSums(x),
    corrected=colSums(y),memberships_lost=colSums(gap),positions_changed=colSums(gap>0L))
  i <- which(gap>0L,arr.ind=TRUE)
  loss[[unit]] <- data.frame(unit,peak=rownames(x)[i[,1]],library=colnames(x)[i[,2]],
                            original=x[i],corrected=y[i],lost=gap[i])
}
summary <- do.call(rbind,counts)
print(aggregate(cbind(memberships_lost,positions_changed)~unit,summary,sum))
write_precise(summary,file.path(out,"edge_effects.tsv"))
write_precise(do.call(rbind,loss),file.path(out,"changed_edges.tsv.gz"))
cat("Saved all library sizes and six alignment count matrices in",out,"\n")
