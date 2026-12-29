# 65_gst_genes/section_65gg23_gst_sampling.R
# Were pooled CAC changes available in the same windows as the GST test?
# Unit    A February DiffBind peak. Keep gains, losses and subthreshold tests separate.
# Inputs  GST annotation, the two mm10 masks from 03a and 66l4 pooled-window results.
# Outputs 65_gst_genes/tables/{gst_validation.rds,gst_exclusion.tsv.gz,
#         counts.tsv,verification_sample.tsv.gz,near_five_points.tsv,gst_directions.tsv}.
# From research/R in mariner_env run
# Rscript 65_gst_genes/section_65gg23_gst_sampling.R

suppressPackageStartupMessages(library(data.table))
source("65_gst_genes/gene_inputs.R")
source("shared/decimal_input.R")
source("shared/intervals.R")
seed <- 80203L
n_controls <- 1200L
fields <- c("seqnames","start","end","width","Fold","FDR","Conc_mut","Conc_ctrl")
peaks <- as.data.table(tsv_decimal(table_file("feb"),fields))
pilot <- readRDS(file.path(assay_tables,"GST401_inputs.rds"))
read_mask <- function(path) fread(file.path(assay_root,path),header=FALSE,select=1:3,
                                  col.names=c("chrom","start","end"))
cre <- read_mask("tads/cre_artifact_blacklist.bed")
artifact <- read_mask("abc/reference/mm10_merged_blacklist.bed")

# 1. Convert only the left coordinate. Identify autosomal windows and
# exclude an entire peak when any base intersects the Cre mask.
setnames(peaks,"seqnames","chrom")
peaks[,input_row:=.I]
peaks[,start:=start-1L]
position <- c("chrom","start","end")
stopifnot(!anyDuplicated(peaks,by=position),all(peaks$end-peaks$start==peaks$width))
peaks[,autosome:=chrom %in% autosomes]
peaks[,cre_hit:=overlaps_bed(peaks,cre)]
peaks[,artifact_hit:=overlaps_bed(peaks,artifact)]
print(peaks[,.N,by=.(autosome,cre_hit,artifact_hit)])
write_precise(peaks[!autosome | cre_hit],file.path(gene_out,"gst_exclusion.tsv.gz"))
d <- peaks[autosome & !cre_hit]
d[,group:=fcase(FDR>=threshold,"invariant",Fold>0,"up",default="down")]
directions <- d[,.(loss=sum(Conc_mut<Conc_ctrl),equal=sum(Conc_mut==Conc_ctrl),
                    gain=sum(Conc_mut>Conc_ctrl)),by=group]
print(directions)
write_precise(directions,file.path(gene_out,"gst_directions.tsv"))

# 2. The all-peak join used lexical chromosome order. Keep both Fold
# values, as the 66l4 predictors passed through single-precision storage.
features <- pilot[,.(chrom=chr,start,end,row,Fold_panel=Fold,group_panel=group,nref_200,n_CAC,
        adult_mCG_diff,adult_hCG_diff,CAC_n,CAC_delta,CA_delta,CTC_delta,CC_delta,cg_mc_lfc,cg_hmc_lfc)]
stopifnot(!anyDuplicated(features,by=position))
x <- merge(d,features,by=position,all=TRUE,sort=TRUE)
missing <- x[is.na(input_row) | is.na(row)]
if (nrow(missing)) {print(head(missing));stop("Unmatched GST interval")}
stopifnot(all(x$group==x$group_panel),max(abs(x$Fold-x$Fold_panel))<1e-6)
x[,verification_row:=.I-1L]
saveRDS(x,file.path(gene_out,"gst_validation.rds"))

# 3. Separate lack of a CG from absence of a measured CAC. A window
# qualifies for the CG-free subset only when it spans exactly 401 bp.
# The review used a tolerance near zero, but a strict cutoff at ±5 pp.
counts <- function(d,subset) {
  z <- d$CAC_delta[is.finite(d$CAC_delta)]
  data.frame(group=d$group[1],subset,n=nrow(d),observed=length(z),
    increase=sum(z>1e-6),decrease=sum(z< -1e-6),gain5=sum(z>5),loss5=sum(z< -5),
    mean_pp=mean(z),median_pp=median(z),gain5_tolerant=sum(z>5+1e-6),loss5_tolerant=sum(z< -5-1e-6))
}
summaries <- rbindlist(lapply(c("down","invariant","up"),function(status) {
  z <- x[group==status]
  rbind(counts(z,"all"),counts(z[artifact_hit==FALSE],"clean"),counts(z[nref_200==0L & width==401L],"noCG"))
}))
print(summaries)
write_precise(summaries,file.path(gene_out,"counts.tsv"))
near <- x[abs(abs(CAC_delta)-5)<=1e-6]
write_precise(near,file.path(gene_out,"near_five_points.tsv"))

# 4. Select every significant peak and a fixed-size random sample of
# below-threshold tests, without replacement. Preserve draw order
# before sorting into chromosome order for direct track queries.
invariant <- x[group=="invariant"]
np <- reticulate::import("numpy",convert=FALSE)
stream <- np$random$RandomState(seed)
draws <- as.integer(array_from_file(stream$choice(as.integer(nrow(invariant)),size=n_controls,replace=FALSE)))+1L
stopifnot(!anyDuplicated(draws))
selected <- rbind(x[group!="invariant"],invariant[draws])
selected[,draw_order:=.I]
setorderv(selected,position)
print(selected[,.N,by=group])
write_precise(selected,file.path(gene_out,"verification_sample.tsv.gz"))
cat("Saved",nrow(selected),"independent verification windows in",gene_out,"\n")
