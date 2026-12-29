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

# Reconstruct the input to Excel SLOPE from 1 - protected fractions.
# A 1e-14 allowance covers binary arithmetic on fractions in [0,1]
# and slopes per minute from no more than six observations.
point <- fresh("time_points.tsv")
book <- fresh("substrates.tsv")
stopifnot(nrow(point)==255*2*6,nrow(book)==255, !anyNA(point$fraction_converted),
          identical(point$included,!is.na(point$fit_value)))
key <- c("column","trial","minute")
compare_tables("54b03_used",point[included==TRUE,.(column,trial,minute,y=fraction_converted)],
               point[included==TRUE,.(column,trial,minute,y=fit_value)],key,"y",1e-14)
compare_tables("54b03_slopes", book[,.(column,trial1,trial2,average=fitted_average)],
  book[,.(column,trial1=sheet_trial1,trial2=sheet_trial2,average=activity)],"column",
  c("trial1","trial2","average"),1e-14)
print(point[,.(fitted=sum(included),all=.N),by=trial])
assay <- fresh("activity.tsv")[unit=="all_sites"]
compare_tables("54b03_retained",assay[,.(hexamer,activity,log2activity,column)],
               replayed("assay.tsv"),"column",c("activity","log2activity"),1e-14)
# Clarify the historical label without adding a missing partner.
print(book[complete==FALSE,.(column,octamer,partner,review_label,reason)])
stopifnot(nrow(assay)==49,uniqueN(assay$hexamer)==38,
          identical(book[complete==FALSE,column],258:259),
          book[column==258,partner]=="C",is.na(book[column==259,partner]),
          all(assay$column<258))
a <- historical_log("tet_source_initial.log")
b <- readLines(file.path(reference,"workbook_initial.log"))
statement <- 'assert len(seq)==8 and seq[3]=="C"'
stopifnot(any(grepl(statement,a,fixed=TRUE)),any(grepl(statement,b,fixed=TRUE)),
          tail(a,1)=="AssertionError",tail(b,1)=="AssertionError")

# Pearson calculations at double precision. The source read back
# 12-significant-digit slopes for the two assay-to-assay comparisons.
# Allow 1e-11 on r² there, 1e-13 for full source velocities and slopes.
reported <- historical_log("tet_source_check.log")
records <- grep("^(all_sites|hexamer_)",reported,value=TRUE)
obs <- rbindlist(lapply(strsplit(records," "),function(row) {
  data.table(unit=row[1],column=row[2],log_after_r2=as.numeric(row[4]),log_before_r2=as.numeric(row[5]))
}))
x <- fresh("activity_agreement.tsv")
compare_tables("54b03_activity",x[,names(obs),with=FALSE],obs,c("unit","column"),
               c("log_after_r2","log_before_r2"),1e-13)
cell <- fresh("cell_agreement.tsv")
dec <- strsplit(grep("^Fig 6G",reported,value=TRUE)," ")[[1]]
compare_tables("54b03_decitabine",cell[1,.(scope,r,r2)],
               data.table(scope=cell$scope[1],r=as.numeric(dec[6]),r2=as.numeric(dec[8])),
               "scope",c("r","r2"),1e-13)
other <- strsplit(grep("^(all|expanded_nonCGI) ",reported,value=TRUE)," ")
compare_tables("54b03_cell",cell[-1,.(scope,r2)],
   data.table(scope=vapply(other,"[","",1),r2=as.numeric(vapply(other,"[","",2))),
   "scope","r2",1e-11)
print(cell)
cat("Corrected one description, with no change to 49 substrates or 18 estimates.\n")
