# 34_regional/section_34u1_gene_measurements.R
# Can individual libraries test the regional association in coding genes?
# Unit  a coding locus with both gene-body chromatin and non-CG DNA measurements
# Inputs  03b gene bodies, 34d metadata, 66a1–2 and 66f1 EM and pilot tables
# Outputs  34_regional/tables/gene_context_{measurements.rds,exclusions.tsv.gz,
#          library_order.tsv}
# Working directory  research/R. Rscript 34_regional/section_34u1_gene_measurements.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/joint_marks.R")
source("shared/decimal_input.R")
out <- "34_regional/tables"
em <- "66_noncg/tables"
pilot <- as.data.table(tsv_decimal(file.path(em,"pilot_genes.tsv.gz")))
setnames(pilot,"chr","chrom")
profile <- as.data.table(read_panel("genes"))
md <- fread(file.path(out,"multi25_metadata.tsv"),colClasses = c(batch = "character"))
counts <- fread(file.path(em,"deep_counts.tsv.gz"))
labels <- fread(file.path(em,"deep_meta.tsv"))
labels <- labels[, .(track = sample_id,condition = genotype,sex,batch = "unknown")]
keys <- c("chrom","start","end","gene_id")
stopifnot(!anyDuplicated(pilot,by = keys),!anyDuplicated(profile,by = keys),
          !anyDuplicated(counts,by = c("gene_id","sample_id")))

# 34u1.1  Match by the versioned gene ID and all three genomic fields -----
# Pilot coverage determines analysis eligibility in 66f1. Record the
# remaining steps separately. Rank within the matched cohort before
# filtering for gene length, overlap and the common CpG minimum.
index <- profile[pilot,on = keys,which = TRUE]
selection <- pilot[, .(chrom,start,end,gene_id,analysis,width,black,n_same)]
selection[, profile_row := index]
selection[, matched := analysis & !is.na(profile_row)]
selection[, sufficient := matched & profile$ncg[profile_row] >= 10L]
selection[, clean := sufficient & !black & n_same == 0L]
selection[, long := clean & width >= 50000L]
print(selection[, .(genes = .N, EM = sum(analysis), measured = sum(matched),
                    sufficient = sum(sufficient), clean = sum(clean), long = sum(long))])
print(head(selection[matched == FALSE]))
fwrite(selection,file.path(out,"gene_context_exclusions.tsv.gz"),sep = "\t")
matched <- selection$matched
gene <- copy(pilot[matched == TRUE])
signals <- profile[index[matched]]
gene[, c("name","ncg") := .(signals$name,signals$ncg)]
stopifnot(all(gene$gene_id == signals$gene_id),all(gene$name == gene$gene_name))

# 34u1.2  Rank the histone and GST measurements once per library ----------
# For each mark retain its control mean, midpoint of the two genotype
# means, and mutant-minus-control shift. These are percentile points.
measurements <- list()
for (label in c("ub","k36me2","k36me3","gst")) {
    samples <- md[stage == "adult" & mark == label][order(condition,replicate)]
    ranks <- column_ranks(as.matrix(signals[, samples$track,with = FALSE]))
    ctrl <- ranks[,samples$condition == "ctrl"]
    mut <- ranks[,samples$condition == "mut"]
    stopifnot(ncol(ctrl) == ncol(mut))
    gene[, (paste0(label,c("_ctrl","_level","_shift"))) :=
        .(replicate_means(ctrl), .5 * replicate_means(ctrl + mut), replicate_means(mut - ctrl))]
    if (label == "gst") measurements$gst <- list(samples = samples,values = ranks)
}
print(gene[name == "Kirrel3", .(gene_id,chrom,start,end,ncg,ub_shift,k36me2_level,k36me2_shift)])

# 34u1.3  Keep eight pools per age, using a common typed CpG denominator --
# Convert stored single-precision fractions to double before multiplying
# by 100 and summing the two classified marks.
for (age in c("adult","P12")) {
    group <- md[stage == age & mark == "mc"]
    group[, track := sub("_mc$","",track)]
    mc <- 100 * as.matrix(signals[,paste0(group$track,"_mc"),with = FALSE])
    hmc <- 100 * as.matrix(signals[,paste0(group$track,"_hmc"),with = FALSE])
    for (endpoint in c("mc","hmc","total")) {
        y <- switch(endpoint,mc = mc,hmc = hmc,total = mc + hmc)
        measurements[[paste(age,endpoint,sep = "_")]] <- list(samples = group,values = y)
    }
}

# 34u1.4  Recompute CA and CY percentages from protected-read counts ------
# Each EM library has its own denominator in each gene. Keep these
# assays separate from the combined EM tracks in 34t1.
lookup <- function(field) {
    x <- dcast(counts,gene_id ~ sample_id,value.var = field)
    setkey(x,gene_id)
    as.matrix(x[gene$gene_id,labels$track,with = FALSE])
}
for (context in c("CA","CY")) {
    protected <- lookup(paste0(context,"_meth_reads"))
    depth <- lookup(paste0(context,"_total_coverage"))
    stopifnot(all(depth > 0),all(protected >= 0 & protected <= depth))
    percent <- 100 * protected / depth
    mutant <- labels$condition == "mut"
    difference <- rowMeans(percent[,mutant]) - rowMeans(percent[,!mutant])
    stopifnot(max(abs(difference - gene[[paste0(context,"_d_raw")]])) < 1e-7)
    measurements[[paste0("deep_",context)]] <- list(samples = labels,values = percent)
}
measurements$deep_CA_minus_CY <- list(samples = labels,
     values = measurements$deep_CA$values - measurements$deep_CY$values)
order <- rbindlist(lapply(measurements,function(x) x$samples[, .(track,condition,sex,batch)]),idcol = "outcome")
fwrite(order,file.path(out,"gene_context_library_order.tsv"),sep = "\t")
saveRDS(list(genes = gene,assays = measurements),file.path(out,"gene_context_measurements.rds"))
cat("Saved per-library measurements, eligible loci and exclusions in",out,"\n")
