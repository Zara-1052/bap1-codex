source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_me1_design/tables"
rerun <- Sys.getenv("BAP1_MD_HISTORY")
# PDF/SVG box decoding exact in md05. Linear transformations
# of positions in points allow 1e-9, individual symbol numbers
# and color assignment exact. Keep row order for tied points.
geometry <- function(name,key,continuous,source=reference) {
  x <- new(name)
  y <- record(source,name)
  if (is.null(key)) {
    x[,row:=.I]
    y[,row:=.I]
    key <- "row"
  }
  compare_tables(paste0("29md_",sub("[.].*","",name)),x,y,key,continuous,1e-9,1e-11)
}
geometry("figure_pca_agreement.tsv","label",c("x0","xscale","y0","yscale","rms","max_error"))
geometry("figure_pca_transform.tsv",c("source","condition","order_in_group"),c("dx","dy"))
geometry("figure_concentration_scale.tsv","base",c("max_abs","median","rms"))
coordinates <- c("x_offset","x_scale","y_offset","y_scale","max_sorted_x","max_sorted_y")
values <- c("Conc","Conc_ctrl","Conc_mut","Fold","p.value","FDR","x","y","observed_x","observed_y","residual")
for (letter in c("B","C")) {
  prefix <- paste0("figure_",letter,"_")
  geometry(paste0(prefix,"ordered_geometry.tsv"),"tolerance",c(coordinates,"max_error"))
  geometry(paste0(prefix,"ordered_points.tsv.gz"),NULL,values)
  geometry(paste0(prefix,"geometry.tsv"),"tolerance",coordinates,rerun)
  geometry(paste0(prefix,"mapped.tsv.gz"),NULL,values,rerun)
}
geometry("figure_C_axis_check.tsv","axis",c("offset","slope","data_offset","data_slope","median_error","max_abs","rms"))
# Check the actual archived and reconstructed feature selections.
for (region in c("coding","ref_raw")) {
  observed <- new(paste0("pca_regions_",region,".tsv.gz"))
  d <- if (region=="coding") old("coding_genes.tsv.gz")[eligible==TRUE] else
      old("coding_references.tsv.gz")[reported==TRUE]
  counts <- old("coding_me1_counts.tsv.gz")[scope==region & mode=="map30"][match(d$id,id)]
  ids <- old("coding_me1_libraries.tsv")$key
  y <- as.matrix(counts[,..ids])
  fitted <- old(paste0("me1_",region,"_estimates.tsv.gz"))[model==paste0(region,"_depth_main")]
  truth <- data.table(id=d$id,all=TRUE,tested=rowSums(y)>=15L,archive=is.finite(d$Fold) & d$FDR<.05,
           date_adjusted_calls=d$id %in% fitted[q<.05,id],positive=rowSums(y==0L)==0L)
  compare_tables(paste0("29md08_",region),observed,truth,"id")
}
pca <- c("scope","normalization","selection","transform")
geometry("me1_library_properties.tsv",c("region","key"),
  c("map30_fraction","unique_fraction","reported_density","median","p99","above_p99_fraction",
   "molecule_weight","scale_raw","scale_depth","scale_TMM","scale_median_ratio"))
geometry("me1_library_correlations.tsv",c(pca[1:3],"left","right"),c("pearson","residual","euclidean"))
geometry("me1_pca_summary.tsv",pca,setdiff(names(old("me1_pca_summary.tsv")),c(pca,"n","full_sep_pc1")))
geometry("me1_pca_samples.tsv",c(pca,"key"),c("pc1","pc2","mean_abs_residual"))
geometry("me1_projection_R.tsv",c("mark","normalization","scope","pc"),
         c("fraction","genotype_abs","collection_abs","archived_abs"))
cat("All scores, PCA and geometry compared.\n")
