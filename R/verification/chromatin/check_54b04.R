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

# Exact labels, denominator, sign and key set. Single-strand estimates
# come from unrounded integer counts. A 1e-12 absolute allowance covers
# double-precision triplicate averaging. Historic pooled rate inputs
# were printed to 12 significant digits on [0,100], so a difference of
# two reported percentages can differ by 1e-10 from their full version.
original <- rbindlist(lapply(c("all","expanded_nonCGI"),function(mask)
   rbindlist(lapply(c("+","-"),function(side) {
     y <- replayed(paste0(mask,side,".tsv"))
     y[, ':='(scope=mask,strand=side)]
   }))))
new <- fresh("profiles.tsv")
measured <- grep("^WGBS_|^ACE_",names(new),value=TRUE)
compare_tables("54b04_profiles",new[strand!="pooled",names(original),with=FALSE],
               original,c("scope","strand","hexamer"),measured,1e-12)
pooled <- rbindlist(lapply(c("all","expanded_nonCGI"),function(mask)
        prior(paste0("rates/",mask,".tsv"))))
pooled[,strand:="pooled"]
compare_tables("54b04_previously_printed",new[strand=="pooled"],pooled[,names(new),with=FALSE],
               c("scope","strand","hexamer"),measured,5e-11)
core_pairs <- fresh("core_pairs.tsv")
stopifnot(nrow(core_pairs)==3456L,all(core_pairs$gap==core_pairs$first-core_pairs$second))
# Capture the source frames before formatting and check both keys and
# measured values. No polarity change is allowed, even near zero.
for (name in c("core","strand","correlations")) {
  x <- fresh(paste0(name,".tsv"))
  y <- replayed(paste0("compare/",name,".full.tsv"))
  key <- switch(name,core=c("scope","core","field"),
                strand=c("scope","core","field","strand"),
                correlations=c("scope","target","predictor"))
  real <- if (name=="correlations") c("r_forward","r_direction") else
            c("mean","opposite","difference","min_difference","max_difference")
  tol <- switch(name,core=1e-10,strand=1e-12,correlations=1e-11)
  compare_tables(paste0("54b04_",name),x,y,key,real,tol,
                 thresholds=setNames(as.list(rep(0,length(real))),real))
  stopifnot(identical(readLines(file.path(reference,"compare",paste0(name,".tsv"))),
                      historical_log(paste0("compare/",name,".tsv"))))
}
signed <- grep("plus/minus orientation concordance",historical_log("tet_compare.log"),value=TRUE)
r <- rbindlist(lapply(strsplit(signed," "),function(v)
                data.table(scope=v[1],field=v[2],r=as.numeric(v[6]))))
compare_tables("54b04_orientation",fresh("orientation.tsv"),r,c("scope","field"),"r",1e-13)
print(fresh("strand.tsv")[scope=="expanded_nonCGI" & core=="CCGT" & field=="ACE_pp_per_h"])
