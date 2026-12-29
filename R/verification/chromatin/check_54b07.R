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

ec <- "../investigations/evoc_strands/results"
hist <- "54_biochemical_review/historical"
keys <- c("group","rule","state")
by_cell <- c(keys,"binary_discordance","favored","other")
q <- fresh("evoc_screens.tsv")
raw <- read_tsv(ec,"rates_by_screen.tsv.gz")
old <- raw[group %in% q$group & rule %in% q$rule & method=="strong" &
           effect %in% q$state & chemical %in% q$chemical]
setnames(old,"effect","state")
# All 1,536 margin cells must recover the printed input on the same screen.
rounded <- copy(q)
for (k in c("favored","other")) set(rounded,j=k,value=as.numeric(sprintf("%.12g",q[[k]])))
compare_tables("54b07_screens",rounded,old[,names(q),with=FALSE],c(keys,"screen","sex","chemical"))
# Recreate the original decimals. Tolerate only reductions/parser error
# of 1e-13 points and require exact signs even at tiny negative zeros.
old_bounds <- replayed("feasibility.full.tsv")
old_cells <- replayed("hypothetical.full.tsv")
real <- setdiff(names(old_bounds),c(keys,"n_min","n_max"))
compare_tables("54b07_historical_bounds",read_tsv(hist,"feasibility.tsv"),old_bounds,keys,real,
               1e-13,thresholds=setNames(rep(list(0),length(real)),real))
compare_tables("54b07_historical_cells",read_tsv(hist,"hypothetical.tsv"),old_cells,by_cell,
               "possible_percent",1e-13,thresholds=list(possible_percent=0))
stopifnot(identical(historical_log("feasibility.tsv"),readLines(file.path(reference,"feasibility.tsv"))),
          identical(historical_log("hypothetical.tsv"),readLines(file.path(reference,"hypothetical.tsv"))))
reason <- "ValueError: setting an array element with a sequence."
initial <- readLines(file.path(reference,"feasibility_initial.log"))
stopifnot(reason %in% initial,reason %in% historical_log("feasibility_initial.log"))

# Leaving input at full precision can move the last 12-digit unit of
# each total and component. Report effects independently. Exact support,
# no altered gap signs or changed lower-bound direction.
bounds <- fresh("feasibility.tsv")
cells <- fresh("hypothetical.tsv")
change <- merge(cells,old_cells,by=by_cell,suffixes=c("_corrected","_archived"))
change[,delta:=possible_percent_corrected-possible_percent_archived]
chg_bounds <- merge(bounds,old_bounds,by=keys,suffixes=c("_corrected","_archived"))
for (k in real) {
  chg_bounds[, (paste0(k,"_delta")):=get(paste0(k,"_corrected"))-get(paste0(k,"_archived"))]
}
write_precise(change,file.path(checks,"54b07_cell_changes.tsv"))
write_precise(chg_bounds,file.path(checks,"54b07_bound_changes.tsv"))
print(change[,.(negative_before=sum(possible_percent_archived<0),negative_after=sum(possible_percent_corrected<0),
                exact_zeros=sum(possible_percent_corrected==0), largest=max(abs(delta))),by=binary_discordance])
print(change[which.min(possible_percent_archived)])
stopifnot(sum(old_cells$possible_percent<0)==45,
          min(cells$possible_percent)==0,nrow(cells)==768,all(abs(change$delta)<1e-9))
compare_tables("54b07_bounds",bounds,old_bounds,keys,real,1e-9,
               thresholds=setNames(rep(list(0),length(real)),real))
# Test every margin and its signed orientation from the corrected cells.
m <- fresh("margins.tsv")
m[, chemical:=as.character(chemical)]
m <- rbind(m[chemical!="T"],m[chemical=="T",.(group,rule,state,chemical="C",
       favored=100-favored,other=100-other)],fill=TRUE)
mat <- cells[,.(sum=sum(possible_percent),
  binary=sum(possible_percent[(favored=="C")!=(other=="C")])),by=c(keys,"binary_discordance")]
mat <- merge(mat,bounds,by=keys)
stopifnot(max(abs(mat$sum-100))<1e-10,
          all(mat[binary_discordance=="low",abs(binary-min_binary)]<1e-10),
          all(mat[binary_discordance=="high",abs(binary-max_binary)]<1e-10))
for (k in c("favored","other")) {
  pct <- cells[,.(v=sum(possible_percent)),by=c(keys,"binary_discordance",k)]
  setnames(pct,k,"chemical")
  pct <- merge(pct,m,by=c(keys,"chemical"))
  stopifnot(nrow(pct)==192L,max(abs(pct$v-pct[[k]]))<1e-10)
}
cat("All 384 corrected margins and 48 allocation extremes verified.\n")
