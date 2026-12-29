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
out <- "29_me1_prediction/tables"
points <- new("scatter_points.tsv.gz")
base <- old("coding_methyl_forms.tsv.gz")[!is.na(me1) & !is.na(adult)]
for (label in c("all","long_expressed")) {
  d <- if (label=="all") base else base[expressed & gene_bp>=100000L]
  cuts <- quantile(d$me1,seq(.1,.9,.1),names=FALSE)
  d[,decile:=findInterval(me1,cuts,left.open=TRUE)]
  fields <- setdiff(names(points),"group")
  compare_tables(paste0("29mp07_",label),points[group==label,..fields],d[,..fields],"id",
       c("me1","adult","q_adult"),1e-10,thresholds=list(q_adult=.05,me1=0,adult=0))
}
tag <- "methyl_plot_"
for (type in c("deciles","quarters","prediction")) {
  name <- paste0(tag,type,".tsv")
  keys <- switch(type,deciles=c("group","decile"),quarters="quartile",prediction="scope")
  fields <- switch(type,deciles=c("x","y"),quarters=c("first","last","mean"),
       prediction=c("Q2","chr_lo","chr_hi","rmse","sd0"))
  compare_tables(paste0("29mp07_",type),new(name),old(name),keys,fields,1e-9)
}
fit <- old("coding_methyl_associations.tsv")[model=="coding_map30_depth_main" & predictor=="me1" &
           outcome=="adult" & group %in% c("all","long_expressed"),.(group,n,pearson,Q2=R2cv)]
compare_tables("29mp07_labels",new("scatter_statistics.tsv"),fit,"group",c("pearson","Q2"),1e-10)
for (ext in c("","_earlier")) {
  page <- system2("pdftotext",c("-layout",paste0("29_me1_prediction/figures/methyl_genes",ext,".pdf"),"-"),
                stdout=TRUE)
  labels <- c("0.355","0.037","-0.596","0.353","-0.194","0.036","211 / 4","12 / 53",
                if (nzchar(ext)) "All genes" else "All measured")
  stopifnot(all(vapply(labels,function(value)any(grepl(value,page,fixed=TRUE)),TRUE)))
}
cat("Both label variants use the verified coordinates and estimates.\n")
