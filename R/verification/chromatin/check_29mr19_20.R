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
source("verification/chromatin/four_marks.R")
mr_check("29mr19_library","methyl_plot_gene_libraries.tsv","public_name","observed",
        tol=1e-9,rel=0,chars=c("collection_date","birth_date"))
mr_check("29mr19_intervals","methyl_plot_contrasts.tsv",c("measurement","contrast"),tol=1e-9,rel=0)
reference <- old("methyl_disjoint_main_effects.tsv")[mode!="unique" & scale=="meanlog" &
            contrast %in% four_arms & outcome %in% c("adult","rna_25kb")]
expected <- reference[,.(measurement=outcome,group=contrast,x=(match(contrast,four_arms)-1L)%%2L,
      me1=ifelse(grepl("^lowM",contrast),"Lower","Higher"),estimate,label=sprintf("%+.3f",estimate))]
compare_tables("29mr19_points",new("methyl_plot_groups.tsv",chars="label"),expected,
               c("measurement","group"),"estimate",1e-9)
path <- "29_methyl/figures/methyl_groups.pdf"
page <- system2("pdftotext",c("-layout",path,"-"),stdout=TRUE)
stopifnot(all(vapply(c(expected$label,"-0.225","-0.099","-0.126","-0.195","-0.057"),
        function(value)any(grepl(value,page,fixed=TRUE)),TRUE)),!any(grepl("e-17",page,fixed=TRUE)))
d <- new("methyl_plot_positions.tsv")
setorder(d,stage,condition,public_name)
stopifnot(all(d[,.(n=.N),by=.(stage,condition)]$n==c(4L,4L,5L,5L)))
expected <- d[,.(public_name,x=as.integer(stage=="adult")+ifelse(condition=="ctrl",-.15,.15)+
             seq(-.073,.073,length.out=.N),average=mean(observed)),by=.(stage,condition)]
compare_tables("29mr20_locations",d[,names(expected),with=FALSE],expected,"public_name",
               c("x","average"),1e-12)
cat("Four arms and both age effects visible with verified intervals and deterministic positions.\n")
