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
# Raw vertex IDs, sample ordering, occurrence counts, saturated
# histograms and fitted threshold decisions are exact. Use 1e-9
# for linear fit summaries, 1e-7 bp on projected genome endpoints
# around 10^8 bp, and 1e-9 for rank and product-moment summaries.
assess <- function(file,id,fields,limit=1e-9) {
  x <- new(file)
  y <- old(file)
  if (!setequal(names(x),names(y))) print(list(extra=setdiff(names(x),names(y)),missing=setdiff(names(y),names(x))))
  if (is.function(fields)) fields <- fields(y)
  compare_tables(paste0("29md_",sub("[.].*","",file)),x,y,id,fields,limit,1e-12)
}
assess("me1_figure_collections.tsv.gz","id",c("logFC_P63","logFC_P78","q_P63","q_P78"))
reference_hex <- record("verification/chromatin","29md15_hexbin.tsv")
cells <- new("hex_counts.tsv")
compare_tables("29md15_bins",cells[,.(row=.I,x,y,count)],reference_hex[,.(row=.I,x,y,count)],"row",c("x","y"),1e-12)
for (version in c("","_earlier")) {
  page <- system2("pdftotext",c("-layout",paste0("29_me1_design/figures/me1_design",version,".pdf"),"-"),stdout=TRUE)
  labels <- c("19,633","780","65.5%","82.9%","2,954","2,961","1,913","3,921","2,581","2,612")
  stopifnot(all(vapply(labels,function(x)any(grepl(x,page,fixed=TRUE)),TRUE)))
}
key <- c("locus","assay","condition")
assess("figure_D_intervals.tsv",key,c("x0","x1","top","bottom","baseline","bar5k","bp_per_point",
         "horiz_sum","above_median"),1e-10)
assess("figure_D_paths.tsv.gz",c(key,"j","part"),c("x0","y0","x1","y1"),1e-11)
assess("figure_D_genomic_positions.tsv",c("gene","transcript"),c("slope","intercept","scale_bar","center_max",
         "max_end_error","rms_ends","left","right"),1e-7)
assess("figure_D_exons.tsv",c("gene","transcript","exon"),c("position","left_error","right_error","center_error"),1e-7)
assess("figure_D_projected.tsv.gz",c(key,"j","part"),c("x0","y0","x1","y1","genomic_x0","genomic_x1"),1e-7)
note <- new("path_steps.tsv")
print(note[prob==.5,.(paths=.N,empty=sum(n==0),smallest=min(n)),by=rule])
profile_keys <- c("gene","mark","condition","start")
assess("figure_D_profiles.tsv.gz",profile_keys,
       function(x)setdiff(names(x),c(profile_keys,"chrom","used")))
shared <- c("fraction","match_r","slope_match","absolute_error","median_distance")
assess("figure_D_sources.tsv",c("gene","mark","displayed","source"),
       c(shared,"r","diff_r","slope","rank","relative_rmse"))
assess("figure_me3_vertices.tsv",c("file","depicted","locus"),shared)
assess("figure_me3_input.tsv","group",character(),0)
assess("figure_me3_grid_check.tsv",c("group","sample","chrom"),c("r","difference"))
assess("figure_me3_identity_native.tsv",c("file","chrom","site_type","key"),c("rate","corr","step"))
assess("figure_me3_identity_mixture.tsv",c("file","chrom","group"),
       function(x)c("missing_fraction","r2","first_step_r",grep("me3_",names(x),value=TRUE)))
assess("figure_me3_identity_normal.tsv",c("source","sample"),c("rho","rho_height"))
assess("figure_me3_peak_check.tsv",c("source","measured"),c("rho","r"))
cat("Verified interval axes, coding exons, all original profiles and held-chromosome comparisons.\n")
