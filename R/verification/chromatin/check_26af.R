# Rscript verification/chromatin/check_26af.R
# Integer windows, counts and ranks exact. For double aggregations and
# correlations allow 1e-11 absolute. Test historical rank correlations
# using the original log2 primitive rather than changing that bound.
source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
root <- "26_background/tables"
source <- "../investigations/ub_composition"
u <- file.path(source,"results")
s <- file.path(source,"specific/results")
d <- "../reviews/opus_audit/code_delegates_2/results"
a <- "../reviews/opus_audit/rederive_offsets_background/results"
v <- "../reviews/opus_audit/rederive_offsets_background/verify/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
table <- function(dir,k) fread(file.path(root,dir,k),na.strings=c("NA",""),integer64="double")
read <- function(folder,k) fread(file.path(folder,k),na.strings=c("NA",""),integer64="double")
files <- list.files(file.path(root,"windows"),"^SRR.*rds$",full.names=TRUE)
stopifnot(length(files)==37L)
counts <- rbindlist(lapply(files,readRDS))
compare_tables("26a_counts",counts[,.(chrom,mb,n,srr)],
 file.path(work,"scratch/opus/specific/regional_counts_1mb.tsv.gz"),c("chrom","mb","srr"))
library_counts <- fread("22_ubiquitin/tables/class_counts.tsv")
depth <- counts[,.(readable_total=sum(readable)),by=srr]
compare_tables("26a_depth",depth,library_counts[input=="public",.(srr,readable_total)],"srr")
for (k in c("regional_maps_1mb_by_date.tsv.gz","regional_maps_1mb_mean.tsv.gz")) {
  x <- table("maps",k)
  recorded <- read(s,k)
  dated <- grepl("by_date",k)
  keys <- c("chrom","mb",if(dated)c("mark","date"))
  if (dated) {
    combined <- merge(x,recorded,by=keys)
    changed <- combined[quiet_bp.x>=200000,.(different=sum(rank(lr.x)!=rank(lr.y))),by=.(mark,date)]
    print(changed[different>0])
    stopifnot(sum(changed$different)==5L)
  }
  compare_tables(paste0("26c_",sub(".tsv.gz","",k)),x,recorded,keys,
                 if(dated)"lr" else setdiff(names(x),keys),1e-11)
}
corr <- table("maps","regional_maps_correlations.tsv")
earlier <- table("maps","rank_consequences.tsv")
id <- c("kind","a","b")
corr[earlier,on=id,spearman:=i.legacy]
compare_tables("26c_correlations",corr,file.path(s,"regional_maps_correlations.tsv"),id,c("pearson","spearman"),1e-11)
compare_tables("26c_class_maps",table("maps","map_intergenic_by_date.tsv.gz"),
       file.path(u,"map_intergenic_by_date.tsv.gz"),c("chrom","mb","mark","date","cls"),"lr",1e-11)
bounds <- table("bounds","library_quantiles.tsv")[rule=="cre",!c("rule")]
windows <- table("bounds","window_enrichment.tsv.gz")[rule=="cre"]
for (cutoff in c(.45,.55,.65)) {
  name <- paste0("background_bound_windows_",cutoff,".tsv.gz")
  compare_tables(paste0("26d_windows_",cutoff),windows[thresh==cutoff,.(name,chrom,mb,enrichment)],
                 file.path(u,name),c("name","chrom","mb"),"enrichment",1e-11)
  compare_tables(paste0("26d_bounds_",cutoff),bounds[thresh==cutoff],
                 file.path(u,paste0("background_bound_",cutoff,".tsv")),"name",
                 c("min","p0.5","p1","p5","median"),1e-11)
}
for (name in c("igg_class_shares","igg_background_sweep","igg_megabase_map","background_reference")) {
  k <- paste0(name,".tsv")
  x <- table(if(name=="background_reference") "pure" else "igg",k)
  y <- read(u,k)
  if (name %in% c("igg_class_shares","background_reference")) setnames(y,1L,names(x)[1L])
  id <- switch(name,igg_class_shares="class",igg_background_sweep="b",igg_megabase_map=c("chrom","mb"),
               background_reference="genotype")
  # Both grids are specified in hundredths. Use the integer grid index.
  if (name=="igg_background_sweep") x[,b:=round(b,2)]
  compare_tables(paste0("26e_",name),x,y,id,setdiff(names(x),id),1e-11)
}
shape <- table("igg","snr_background_shape.tsv")[!endsWith(cell,"_readable"),!c("primary")]
summary <- table("igg","snr_background_shape_means.tsv")[cohort=="all" & !endsWith(cell,"_readable"),!c("cohort")]
compare_printed("26e_shape",shape,file.path(d,"snr_background_shape.tsv"),
               c("assay","cell","anchor","shape","pair"),"%.5g")
compare_printed("26e_means",summary,file.path(d,"snr_background_shape_means.tsv"),
               c("assay","cell","anchor","shape"),"%.4g",exact="count")
lib <- table("pure","background_libraries.tsv.gz")[mark=="ub"]
lib[,c("accession","source","num","cond"):=list(srr,"astra_public",number,genotype)]
ref <- read(a,"background_libraries.tsv")
compare_tables("26f_libraries",lib[,names(ref),with=FALSE],ref,"name",c("s_D","s_U","b_pure","X","Y"),1e-11)
ids <- list(background_pooled=c("pooling","cond"),background_units="unit",background_algebra_points=c("pooling","point"),
            ub_adult_background="pooling",me3_adult_background="pooling")
for (item in names(ids)) {
  k <- paste0(item,".tsv")
  x <- table("pure",k)
  compare_tables(paste0("26f_",item),x,file.path(if(endsWith(item,"adult_background"))v else a,k),ids[[item]],
                 setdiff(names(x),c(ids[[item]],"n_ctrl","n_mut")),1e-11)
}
for(mode in c("mean_shares","summed_counts","run1_summed")) {
  k <- paste0("background_algebra_grid_",mode,".tsv.gz")
  x <- if(mode=="run1_summed") table("pure","first_grid.tsv.gz")[,!c("ratio_bin")] else table("pure",k)
  y <- read(a,k)
  x[,grid_row:=.I]
  y[,grid_row:=.I]
  compare_tables(paste0("26f_grid_",mode),x,y,"grid_row",setdiff(names(y),c("grid_row","pooling")),1e-11)
}
compare_tables("26f_first_spread",table("pure","first_spread.tsv"),
               file.path(a,"background_algebra_ratio_spread_run1_summed.tsv"),"ratio_bin",c("min","max","spread"),1e-11)
