source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_specificity/tables"
keys <- c("percent","mark","endpoint")
compare_tables("29sp18_curves",new("specificity_plot_curves.tsv"),old("specificity_plot_curves.tsv"),
            keys,c("0","1","mean"),atol=1e-10,thresholds=list("0"=0,"1"=0,mean=0))
eligible <- function(d)d[mark=="H3K36me3" & group=="both_upper_quartile" & assay!="input"]
source <- eligible(old("laas_all_ratios.tsv.gz"))
points <- eligible(old("laas_all_libraries.tsv.gz"))
order <- c("ctrl","mut","P21","P7")
source[,x:=match(cohort,order)-1L]
source[,label:=sprintf("%.2f",ratio)]
points[,x:=match(cohort,order)-1L+if (.N==1L) 0 else seq(-.155,.155,length.out=.N),by=cohort]
compare_tables("29sp18_tracks",new("plotted_libraries.tsv"),points,c("cohort","index"),
               c("x","group_mean","ref_mean","ratio"),1e-10)
x <- new("plotted_means.tsv",chars="label")
vals <- c("group_mean","ref_mean","ratio","min","max","sample_low","sample_high","chrom_low","chrom_high")
compare_tables("29sp18_summary",x,source,"cohort",vals,1e-10,thresholds=list(ratio=1,chrom_low=1,chrom_high=1))
gradient <- old("specificity_P21_gradients.tsv.gz")[strict=="full" & mark=="H3K36me3"]
compare_tables("29sp18_gradient",new("plotted_gradients.tsv"),gradient,c("cohort","decile"),
            c("K27","K36","reference","relative"),1e-10,thresholds=list(relative=1))
pdf <- "29_specificity/figures/specificity.pdf"
image <- "29_specificity/figures/specificity.png"
stopifnot(file.size(pdf)>1000,file.size(image)>1000)
labels <- paste(system2("pdftotext",c(pdf,"-"),stdout=TRUE),collapse=" ")
for (k in c("1,477","200 RNA-poor","0.39","0.25","1.39","1.30","30%")) stopifnot(grepl(k,labels,fixed=TRUE))
cat("Profiles, ranges, markers and figure labels verified.\n")
