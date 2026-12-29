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
replay <- Sys.getenv("BAP1_ME1_REPLAY")
compare_tables("29md01_balance",new("me1_balanced_collection.tsv"),old("me1_balanced_collection.tsv"),
           c("collection","condition","sex"))
compare_tables("29md01_labels",new("me1_label_design.tsv"),old("me1_label_design.tsv"),"assignment")
# Match discrete inclusion, class, missingness and signs. Test
# the real-scale quantities to 1e-10 plus 1e-12 relative and
# the P values to 1e-10 relative only, respecting tiny numbers.
model_check <- function(folder,file,key,continuous,prob=character()) {
  name <- paste0("29md_",sub("[.].*","",file))
  d <- new(file)
  y <- old(file)
  z <- as.data.table(readRDS(file.path(replay,folder,paste0(file,".rds"))))
  if ("omit" %in% names(z)) z[omit=="",omit:=NA_character_]
  threshold <- list(q=.05,q_above_half=.05,plain_bh=.05,standard_bh=.05,logFC=c(-.5,0,.5),lfc=0)
  for (version in c("published","replayed")) {
    expected <- if (version=="published") y else z
    label <- paste(name,version,sep="_")
    kept <- setdiff(names(d),prob)
    compare_tables(label,d[,..kept],expected[,..kept],key,continuous,1e-10,1e-12,threshold)
    if (length(prob)) {
      fields <- c(key,prob)
      compare_tables(paste0(label,"_prob"),d[,..fields],expected[,..fields],key,
                      prob,0,1e-10,threshold)
    }
  }
}
audit <- c("dispersion","ql_median","df_prior","median","median_abs")
for (region in c("coding","ref_raw")) {
  prefix <- paste0("me1_",region,"_")
  model_check(region,paste0(prefix,"designs.tsv"),"model",audit)
  model_check(region,paste0(prefix,"offsets.tsv"),c("model","key"),c("factor","effective"))
  model_check(region,paste0(prefix,"estimates.tsv.gz"),c("model","id"),"logFC",c("p","q","q_above_half"))
  model_check(region,paste0(prefix,"deseq_scales.tsv"),c("model","key"),"size_factor")
  model_check(region,paste0(prefix,"deseq_summary.tsv"),c("model","adjustment"),
         c("edge_pearson","edge_rank","median","dispersion"))
  model_check(region,paste0(prefix,"deseq_genes.tsv.gz"),c("model","id"),c("baseMean","lfc","se","max_cook"),
               c("raw_p","plain_bh","standard_p","standard_bh"))
  data <- readRDS(file.path(out,paste0(region,"_inputs.rds")))
  designs <- readRDS(file.path(out,paste0(prefix,"eligibility.rds")))
  for (model in designs) {
    ids <- rownames(model$design)
    keep <- rowSums(data$counts[,ids])>=15L
    stopifnot(identical(model$excluded,data$d$id[!keep]),qr(model$design)$rank==ncol(model$design))
  }
}
for (scale in c("depth","TMM")) {
  folder <- paste0("labels_",scale)
  model_check(folder,paste0("me1_",folder,".tsv"),"assignment",audit)
}
# Check every SVG and PDF primitive with original order. Position
# differences from parsing the same rendered decimal allow 1e-12.
compare_tables("29md05_files",new("figure_s5_files.tsv"),old("figure_s5_files.tsv"),"path")
for (file in c("figure_s5_labels.tsv","figure_s5_vectors.tsv.gz","figure_pca_points.tsv",
           paste0("figure_heatmap_",c("initial","v2","v3"),".tsv.gz"))) {
  x <- new(file)
  y <- old(file)
  x[,row:=.I]
  y[,row:=.I]
  numeric <- intersect(names(y),c("x","y","x0","y0","x1","y1","width","height"))
  compare_tables(paste0("29md05_",sub("[.].*","",file)),x,y,"row",numeric,1e-12)
}
