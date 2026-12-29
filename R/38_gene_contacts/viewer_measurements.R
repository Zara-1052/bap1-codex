# 38_gene_contacts/viewer_measurements.R
# The browser and R display the same acquisition-ordered pool values.
# Keep the export column names equal to the labels of the original viewer.
display_values <- function(values) {
    raw <- writeBin(as.vector(t(values)), raw(), size=4L, endian="little")
    z <- readBin(raw,"numeric",size=4L,n=length(values),endian="little")
    matrix(z,ncol=ncol(values),byrow=TRUE,dimnames=dimnames(values))
}
# Each export has identifiers, physical coordinates, chromatin ranks,
# three measured percentages per library and their derived share.
profile_export <- function(positions, rows) {
    ids <- positions$rows[rows]
    values <- display_values(positions$values[rows,,drop=FALSE])
    libraries <- positions$libraries$sample_id
    metadata <- data.table(gene_id=ids$gene_id,symbol=ids$name,mm10_chr=ids$chrom,
        start=5000L*values[,"offset"],end=5000L*(values[,"offset"]+1L),nCG=values[,"n"],
        within_group=c("Low","Middle","High")[values[,"tier"]+2L],
        P20_signal=values[,"P20"],P21_log2_ratio=values[,"P21"],adult_ub_rank_change=values[,"d_adult_ub"],
        adult_ac_rank_change=values[,"d_adult_ac"],adult_atac_rank_change=values[,"d_adult_atac"],
        adult_me3_rank_change=values[,"d_adult_me3"])
    stopifnot(all(metadata$start==ids$start))
    methyl <- values[,paste0("M",0:15),drop=FALSE]
    hydroxy <- values[,paste0("H",0:15),drop=FALSE]
    total <- values[,paste0("T",0:15),drop=FALSE]
    stopifnot(all(methyl+hydroxy>0))
    share <- 100 * hydroxy / (hydroxy + methyl)
    dna <- cbind(methyl,hydroxy,total,share)
    colnames(dna) <- unlist(lapply(c("M","H","T","F"),paste,libraries,sep="_pct_"))
    cbind(metadata,as.data.table(dna))
}
# The display averages the four pools within each genotype, while the
# plotted difference subtracts control from mutant. Preserve addition
# order for both tied values and sign checks near zero.
group_means <- function(value) {
    stopifnot(ncol(value)==8L)
    average <- function(z) (z[,1]+z[,2]+z[,3]+z[,4])/4
    control <- average(value[,1:4,drop=FALSE])
    mutant <- average(value[,5:8,drop=FALSE])
    data.table(control,mutant,change=mutant-control)
}
# Rescale one gene at a time. The control and mutant axes have the same
# percent range. The change axis is symmetric about zero.
profile_limits <- function(position) {
    data.table(acetylation=max(position$P20_signal),
        percent=max(10,ceiling(max(position$control,position$mutant)/10)*10),
        change=max(1,ceiling(max(abs(position$change))/2)*2))
}
