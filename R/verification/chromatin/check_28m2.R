# Rscript verification/chromatin/check_28m2.R from research/R
# Verify old panel values at the four decimals printed by the first
# source. Test all split IDs and eligibility exactly. Unrounded effects
# allow the 1e-11 error used for 28i log ratios and date means.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
reference <- "../investigations/ub_composition/specific/results"
history <- "verification/chromatin/history"
saved <- file.path(history,"check_density")
dir.create(saved,showWarnings=FALSE)
plots <- "28_specificity/tables/plots"
out <- file.path(plots,"density_support")

# 1. Establish that panels A–C and F used the same complete source inputs
# compared by check_28m.R. Read Git blobs as bytes without a checkout.
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
git <- function(args) system2("git",c("--no-pager","--no-optional-locks","-C","..",args),stdout=TRUE)
files <- c("hox_by_date.tsv","regional_maps_1mb_by_date.tsv.gz","regional_maps_1mb_mean.tsv.gz",
           "summary/tails_summary.tsv","summary/density_summary.tsv")
records <- rbindlist(lapply(files,function(file) {
  path <- file.path(sub("^[.][.]/","",reference),file)
  info <- strsplit(git(c("ls-tree","-l","5794ed59","--",path)),"[[:space:]]+")[[1L]]
  stopifnot(info[2]=="blob",info[5]==path)
  connection <- pipe(paste("git --no-pager --no-optional-locks -C .. cat-file blob",info[3]),"rb")
  bytes <- readBin(connection,"raw",n=as.numeric(info[4])+1L)
  close(connection)
  stopifnot(length(bytes)==as.numeric(info[4]))
  h <- digest::digest(bytes,algo="sha256",serialize=FALSE)
  now <- digest::digest(file=file.path(reference,file),algo="sha256")
  stopifnot(identical(h,now))
  data.table(source=path,object=info[3],previous=h,current=now)
}))
fwrite(records,file.path(saved,"inputs.tsv"),sep="\t")
for (file in c("AB_tails.tsv","C_hox.tsv")) {
  paths <- file.path(plots,c("initial","historical"),file)
  stopifnot(uniqueN(unname(tools::md5sum(paths)))==1L)
}
old <- fread(file.path(history,"density/density_summary.tsv"))
expected <- old[universe=="me3" & subset=="me3_all" & ref %in% c("local250","q01") & n>=20,
                .(ref,set=ifelse(set=="peaks",set,paste0(set,"_all")),decile,n,held,held_min,held_max,x=decile+1L)]
current <- fread(file.path(plots,"initial/DE_density.tsv"))
compare_tables("earlier",current[,names(expected),with=FALSE],expected,c("ref","set","decile"),directory=saved)

# 2. Rebuild the first-versus-restricted comparison without pooling splits
# with fewer than 20 windows. This tests the absence as well as presence
# of a plotted point and all source windows used to calculate a range.
raw <- rbindlist(lapply(c("q01","local250"),function(reference_id) {
  fread(file.path(reference,paste0("density_strata_ubpeak_check_",reference_id,".tsv")),na.strings=c("","NA"))
}))
stopifnot(nrow(raw)==600L,all((raw$n>=20L)==is.finite(raw$held_set_excess)))
raw[,kind:=sub("_no_ub_peak$|_all$","",set)]
first <- raw[endsWith(set,"_all"),.(ref,kind,sel,decile,n_first=n,held_set_excess_first=held_set_excess)]
revised <- raw[endsWith(set,"_no_ub_peak"),.(ref,kind,sel,decile,n_restricted=n,held_set_excess_restricted=held_set_excess)]
ids <- c("ref","kind","sel","decile")
entire <- merge(first,revised,by=ids,all=TRUE)
entire[,available_first:=is.finite(held_set_excess_first)]
entire[,available_restricted:=is.finite(held_set_excess_restricted)]
entire[,removed:=n_first-n_restricted]
entire[,delta:=held_set_excess_restricted-held_set_excess_first]
entire[,x:=decile+1L]
compare_tables("splits",file.path(out,"splits.tsv"),entire,ids,
               c("held_set_excess_first","held_set_excess_restricted","delta"),atol=1e-11,
               thresholds=list(held_set_excess_first=0,held_set_excess_restricted=0),directory=saved)
mean_defined <- function(x) if (all(is.na(x))) NA_real_ else sum(x,na.rm=TRUE)/sum(is.finite(x))
shifts <- entire[,.(splits_first=sum(available_first),splits_restricted=sum(available_restricted),
      mean_first=mean_defined(held_set_excess_first),mean_restricted=mean_defined(held_set_excess_restricted),
      paired_change=mean_defined(delta)),by=.(ref,kind,x)]
shifts[,change:=mean_restricted-mean_first]
shifts[,composition_change:=change-paired_change]
shifts[,sign_change:=sign(mean_first)!=sign(mean_restricted)]
compare_tables("shifts",file.path(out,"effects.tsv"),shifts,c("ref","kind","x"),
               c("mean_first","mean_restricted","change","paired_change","composition_change"),
               atol=1e-11,directory=saved)
support <- raw[is.finite(held_set_excess),.(supported_splits=.N),by=.(ref,set,decile)]
for (branch in c("initial","historical")) {
  d <- fread(file.path(plots,branch,"DE_density.tsv"))
  selected <- if (branch=="initial") support[set=="peaks" | endsWith(set,"_all")] else
    support[set=="peaks" | endsWith(set,"_no_ub_peak")]
  compare_tables(paste0("support_",branch),d[,names(selected),with=FALSE],selected,
                 c("ref","set","decile"),directory=saved)
}
# The four existing releases must preserve all plotted values. Only
# their captions change. Compare all rendered PNGs between start rules
# in check_23co13_15.R.
prior <- "verification/chromatin/iterations/28m/plots"
files <- list.files(prior,recursive=TRUE)
stopifnot(identical(unname(tools::md5sum(file.path(prior,files))),
                    unname(tools::md5sum(file.path(plots,files)))))
cat(length(files),"previous plot tables remain byte-identical\n")
print(shifts[which.max(abs(change))])
print(fread(file.path(out,"support.tsv")))
