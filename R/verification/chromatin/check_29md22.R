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
d <- new("s5_denominators.tsv")
report <- old("figure_B_ordered_points.tsv.gz")
selected <- old("figure_C_ordered_points.tsv.gz")
compare_tables("29md22_mito",new("s5_mitochondrial.tsv")[,names(report),with=FALSE],
      report[seqnames=="chrM"],c("seqnames","start","end"),
      c("Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR","x","y","observed_x","observed_y","residual"),1e-9)
x <- new("s5_units.tsv")
compare_tables("29md22_concentration",x[,!"converted_log10"],selected[,names(x)[names(x)!="converted_log10"],with=FALSE],
        c("seqnames","start","end"),c("Fold","FDR","Conc"),1e-12)
stopifnot(all(d$rows==c(20526L,20519L,2519L)),all(d$gain==c(458L,458L,4L)),all(d$loss==c(344L,344L,37L)),
       length(unique(round(d$loss_percent[1:2],1)))==1L,length(unique(round(d$gain_percent[1:2],1)))==1L)
text <- system2("pdftotext",c("-layout","29_me1_design/figures/s5_units.pdf","-"),stdout=TRUE)
for (entry in c("20,526","20,519","802 identified","log2 mean normalized")) stopifnot(any(grepl(entry,text,fixed=TRUE)))
print(d)
cat("Corrected interval and log units with all calls retained.\n")
