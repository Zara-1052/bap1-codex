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
out <- "29_normal_reference/tables"
# The original R comparison read the shortest decimal strings
# in both supplied files. Record exact disagreement at that
# boundary, then check all row indices, deciles and model terms.
sheet <- read.delim(file.path(reference,"parmar_8C.tsv.gz"),check.names=FALSE)
paired <- read.delim(file.path(reference,"parmar_remeasured.tsv.gz"),check.names=FALSE)
first <- match(paired$name,sheet$name)
a <- as.matrix(sheet[first,-1])
b <- as.matrix(paired[,colnames(a)])
exact <- tryCatch({stopifnot(all(a==b));FALSE},error=function(e)TRUE)
stopifnot(exact)
difference <- which(a!=b,arr.ind=TRUE)
x <- new("worksheet_precision.tsv")
stopifnot(nrow(x)==nrow(difference),all(x$excel_row==first[difference[,1L]]+1L),
     identical(x$name,paired$name[difference[,1L]]),identical(x$field,colnames(a)[difference[,2L]]),
     all(x$error==abs(a[difference]-b[difference])),all(x$error<1e-12))
print(x)
# Confirm that the old script failed and the amended version
# passed at the same indeterminate decimal.
logs <- file.path(reference,"../logs")
stopifnot(any(grepl("Execution halted",readLines(file.path(logs,"normal_published_check.log")))),
     any(grepl("Maximum corresponding numeric error",readLines(file.path(logs,"normal_figure_check.log")))))
impact <- new("worksheet_precision_impact.tsv")
stopifnot(all(impact$changed_ranks==0L),uniqueN(impact$assigned)==1L,
          max(abs(diff(impact$pearson)),abs(diff(impact$spearman)))<1e-12)
mean_rna <- rowMeans(sheet[,c("rna1","rna2")])
positive <- mean_rna>0
eligible <- data.table(excel_row=seq_along(mean_rna)+1L,all=TRUE,named=sheet$name %in% paired$name,
       positive,above_1=mean_rna>1,above_10=mean_rna>10,upper_positive=mean_rna>median(mean_rna[positive]),
       lower_positive=positive & mean_rna<=median(mean_rna[positive]))
compare_tables("29no16_groups",new("figure8_eligibility.tsv.gz"),eligible,"excel_row")
check <- function(id,path,key,values,limit=1e-10) {
  compare_tables(paste0("29no",id),new(path),old(path),key,values,limit,1e-13)
}
check("16_correlations","parmar_figure8_correlations.tsv",c("group","H3K27me1","RNA"),c("pearson","spearman","log_pearson"))
bins <- c("rna_min","rna_median","rna_max","me1_median","me1_p25","me1_p75","me1_mean")
check("16_bins","parmar_figure8_bins.tsv","group",bins)
check("17_groups","parmar_figure8_plot.tsv","group",c(bins,"me1_1","me1_2"))
check("17_points","parmar_figure8_points.tsv.gz","excel_row",c("mean_me1","mean_RNA"))
# The historical title is the only source difference between plots.
old_title <- readLines(file.path(reference,"../earlier/normal/plot_normal_source.py"))
current <- readLines(file.path(reference,"../code/plot_normal_source.py"))
stopifnot(length(current)==length(old_title),sum(current!=old_title)==1L)
print(c(old_title[current!=old_title],current[current!=old_title]))
check("18_genes","normal_plot_genes.tsv","id",c("change_normal","initial_normal","change_me1","late","normal_residual","bap1_residual"))
check("18_bins","normal_plot_deciles.tsv",c("term","decile"),c("median","x","y","estimate"))
check("18_libraries","normal_plot_individuals.tsv",c("term","sample"),c("coefficient","shown","group_mean","x_group"))
check("18_effects","normal_plot_slopes.tsv",c("term","population"),c("estimate","variance","low","high",
       "chr_low","chr_high","min_omission","max_omission","P63","P78"))
# Reassign every decile from the archived x coordinates,
# and check the actual positional offsets used in 19.
genes <- old("normal_plot_genes.tsv")
rows <- new("age_decile_assignment.tsv.gz")
for (label in c("age","age_at_fixed_adult")) {
  x <- if (label=="age") genes$change_normal else genes$normal_residual
  y <- if (label=="age") genes$change_me1 else genes$bap1_residual
  cutoffs <- as.numeric(quantile(x,seq(0,1,.1)))
  arm <- findInterval(x,cutoffs[2:10],left.open=TRUE)
  compare_tables(paste0("29no19_",label),rows[term==label],data.table(id=genes$id,decile=arm,x,y,term=label),
       c("id","term"),c("x","y"),1e-10)
}
s <- old("normal_plot_individuals.tsv")
z <- s[,.(sample,term,condition,rep,age,x=x_group+c(-.23,-.08,.08,.23)[rep],shown,x_group,group_mean)]
compare_tables("29no19_library_plot",new("library_coordinates.tsv"),z,c("sample","term"),c("shown","x","x_group","group_mean"),1e-10)
estimates <- old("normal_plot_slopes.tsv")
pop <- c("all","short","long","interior","sites")
z <- estimates[,.(population,term,n,estimate,low,high,y=5-match(population,pop)+ifelse(term=="age",.13,-.13))]
compare_tables("29no19_intervals",new("interval_coordinates.tsv"),z,c("population","term"),c("estimate","low","high","y"),
       1e-10,thresholds=list(low=0,high=0))

