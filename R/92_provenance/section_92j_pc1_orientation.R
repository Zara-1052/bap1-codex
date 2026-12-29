# 92_provenance/section_92j_pc1_orientation.R
# Does higher PC1 describe the active side of each compartment comparison?
# Unit  a chromosome within a library or genotype average, using shared 25 kb bins
# Inputs  33a joint grid, two laboratory HOMER exports and control H3K27ac peaks
# Outputs  92_provenance/tables/pc1/ with all scores, assigned bins and signs
# Working directory  research/R. Rscript 92_provenance/section_92j_pc1_orientation.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- "92_provenance/tables/pc1"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
pc <- as.data.table(readRDS("33_compartments/tables/pc1_bins.rds"))
lab <- "/data2/rs_256"
homer <- file.path(lab,"hic/Homer_ref")
ac <- read_bed(file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"))
ages <- c("P13","adult")
ids <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
features <- c("ntss","adult_ac_bp","adult_me3_bp","adult_ub_bp")
stopifnot(!anyDuplicated(pc,by=c("chrom","start")),all(pc$end-pc$start==25000L))

# 92j.1  Reconstruct both means and the mutant minus control difference ----
# Add three doubles explicitly in replicate order, as in 31b. A minute
# rounding difference in a mean can affect rank ties.
contrast <- lapply(ages,function(stage) {
    h <- fread(file.path(homer,paste0(stage,"_compartments.txt")),select=c("seqnames","start","end","Difference"))
    setnames(h,c("seqnames","end"),c("chrom","homer_end"))
    stopifnot(!anyDuplicated(h,by=c("chrom","start")))
    value <- function(k) pc[[paste0(stage,"_",k)]]
    ctrl <- (value(ids[1])+value(ids[2])+value(ids[3]))/3
    mut <- (value(ids[4])+value(ids[5])+value(ids[6]))/3
    x <- data.table(age=stage,chrom=pc$chrom,start=pc$start,end=pc$end,
         ctrl_error=ctrl-value("ctrl"),mut_error=mut-value("mut"),
         reconstructed=mut-ctrl,change=value("change"))
    x <- merge(x,h,by=c("chrom","start"),all.x=TRUE,sort=FALSE)
    x[,`:=`(change_error=reconstructed-change,homer_error=change-Difference)]
    x
})
differences <- rbindlist(contrast)
unmatched <- differences[is.na(Difference) | homer_end!=end]
if (nrow(unmatched)) print(unmatched[1])
depth <- differences[,.(rows=.N,matched=sum(!is.na(Difference)),ctrl=max(abs(ctrl_error)),
               mut=max(abs(mut_error)),change=max(abs(change_error)),homer=max(abs(homer_error))),by=age]
print(depth)
write_precise(differences,file.path(out,"homer_differences.tsv.gz"))
write_precise(depth,file.path(out,"homer_summary.tsv"))

# 92j.2  Look for a reversed library or chromosome -------------------------
# Positive correlations with transcription starts or acetylated bases
# support the usual A-positive sign. Test H3K27me3 and H2AK119ub too,
# without requiring them to show the opposite sign.
orient <- agreement <- individual <- list()
for (stage in ages) {
    columns <- paste(stage,ids,sep="_")
    summaries <- paste(stage,c("ctrl","mut"),sep="_")
    x <- pc[,{
        rho <- cor(as.matrix(.SD[,c(columns,summaries),with=FALSE]),
                   as.matrix(.SD[,features,with=FALSE]),method="spearman")
        colnames(rho) <- paste0("rho_",features)
        cbind(data.table(lib=c(ids,"ctrl","mut"),n_bins=.N),as.data.table(rho))
    },by=chrom]
    orient[[stage]] <- x
    pairs <- pc[,{
        rho <- cor(as.matrix(.SD),method="spearman")
        at <- which(upper.tri(rho),arr.ind=TRUE)
        list(a=ids[at[,1]],b=ids[at[,2]],rho=rho[at])
    },by=chrom,.SDcols=columns]
    individual[[stage]] <- pairs
    agreement[[stage]] <- pairs[,.(min_interlibrary_rho=min(rho),
                                 median_interlibrary_rho=median(rho)),by=chrom]
}
agreement$P13_vs_adult_ctrl <- pc[,.(min_interlibrary_rho=cor(P13_ctrl,adult_ctrl,method="spearman"),
                              median_interlibrary_rho=NA_real_),by=chrom]
orientation <- rbindlist(orient,idcol="age")
support <- rbindlist(agreement,idcol="age")
print(orientation[,.(tested=.N,ntss_nonpositive=sum(rho_ntss<=0),ac_nonpositive=sum(rho_adult_ac_bp<=0),
                         me3_nonnegative=sum(rho_adult_me3_bp>=0))])
print(support[,.(minimum=min(min_interlibrary_rho)),by=age])
print(orientation[rho_ntss<=0])
write_precise(orientation,file.path(out,"orientation.tsv"))
write_precise(support,file.path(out,"agreement.tsv"))
write_precise(rbindlist(individual,idcol="age"),file.path(out,"paired_ranks.tsv"))

# 92j.3  Verify direction with a separate H3K27ac count -------------------
# The second test counted touched 50 bp bins, giving a partial overlap
# the same weight as a complete bin. Recalculate every rank with pairwise
# missingness. Include the nullable peak totals treated as floats there.
fields <- grep("^((P13|adult)_(ctrl|mut|change)($|_M)|did$|(P12|adult)_H.*_(fold|ctrl|n)$)",
               names(pc),value=TRUE)
pc[,ac_bins:={
    intervals <- ac[chrom==.BY$chrom]
    covered <- overlap_bins(intervals,max(end)%/%50L+1L)
    integral <- c(0,cumsum(covered))
    integral[end%/%50L+1L]-integral[start%/%50L+1L]
},by=chrom]
spot <- pc[,{
    rho <- vapply(.SD,function(x) cor(x,ac_bins,use="complete.obs",method="spearman"),numeric(1))
    list(col=names(rho),rho=unname(rho),n_used=vapply(.SD,function(x) sum(!is.na(x)),integer(1)))
},by=chrom,.SDcols=fields]
summary <- spot[,.(minimum=min(rho),median=median(rho),maximum=max(rho),positive=sum(rho>0),n=.N),by=col]
print(summary[grepl("^(P13|adult)_(mut|ctrl|change)$",col)])
write_precise(pc[,.(chrom,start,end,adult_ac_bp,ac_bins)],file.path(out,"ac_bins.tsv.gz"))
write_precise(spot,file.path(out,"orientation_50bp.tsv"))
write_precise(summary,file.path(out,"orientation_summary.tsv"))
cat("Saved",nrow(spot),"separate 50 bp orientation checks under",out,"\n")
