source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

# Half a last printed unit of a 12-digit hourly rate (absolute rate
# below 10) times 12 h is 6e-11 points. Add 1e-13 for arithmetic.
x <- fresh("tet_plot.tsv")
old <- replayed("tet_plot.full.tsv")
stopifnot(identical(x$name,old$name),identical(x$kind,old$kind),
          identical(x$assay,old$assay),identical(x$core,old$core))
compare_tables("54b05_plot",x[,names(old),with=FALSE],old,c("assay","core","kind","name"),
               "difference_pp",6.01e-11,thresholds=list(difference_pp=0))
old[,group:=match(core,c("ACGA","CCGA","CCGT"))-1L]
old[,x:=group+switch(kind[1],hexamer=seq(-.29,.045,length.out=16),
              two_libraries=seq(.145,.31,length.out=9),summary=-.12),by=.(assay,core,kind)]
stopifnot(max(abs(x$x-old$x))<1e-14,all(old$group==x$group))
bars <- fresh("tet_labels.tsv",classes=c(label="character"))
expected <- old[kind=="hexamer",.(mean_pp=mean(difference_pp),positive=sum(difference_pp>0),
        text_y=max(0,difference_pp)+ifelse(assay[1]=="WGBS",.65,.95),
        label=sprintf("%+.2f",mean(difference_pp))),by=.(assay,core)]
compare_tables("54b05_labels",bars[,names(expected),with=FALSE],expected,c("assay","core"),
               c("mean_pp","text_y"),6.01e-11)
# The initial and label-only renderings were overwritten. The six
# preserved summary lines survive in each of the three archived logs.
for (stage in c("plot_tet_initial.log","plot_tet_label.log","plot_tet.log")) {
  log <- historical_log(stage)
  lines <- trimws(grep("summary",log,value=TRUE))
  observed <- read.table(text=lines,col.names=c("assay","core","other","kind","name","mean_pp"))
  compare_tables(paste0("54b05_",sub("[.]log","",stage)),bars[,.(assay,core,mean_pp=round(mean_pp,6))],
                 as.data.table(observed)[,.(assay,core,mean_pp)],c("assay","core"))
}
sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
for (file in c("tet_plot.tsv","tet.pdf","tet.png"))
  stopifnot(sha(file.path(reference,file))==sha(file.path(study,file)))
path <- "54_biochemical_review/figures/tet.pdf"
text <- system2("pdftotext",c("-layout",path,"-"),stdout=TRUE)
for (value in c(bars$label,"Loss of WGBS protection","Gain of ACE protection",
                "ACGA − TCGT","CCGA − TCGG","CCGT − ACGG")) {
  if (!any(grepl(value,text,fixed=TRUE))) stop("Missing figure label ",value)
}
print(bars)
cat("Inspected original and regenerated raster plus rendered R PDF. Axes, limits, signs, labels and grouping agree.\n")
