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
source("verification/chromatin/compare_29s.R")
out <- file.path(out,"noncg")
exact <- c("n0","n","n_per_group","min_coverage","med_coverage","nchrom")
traces <- c("n_window_sides","n_windows","n_cytosines","median_cytosines")
signs <- c("estimate","low","high","unpaired_low","unpaired_high","chr_low","chr_high",
           "upper_change","lower_change")
for (source in c("pilot","combined")) {
  root <- paste0("side_noncg_",source)
  label <- paste0("29s18_",source)
  key <- c("source","context","scope","min_n")
  side_check(label,paste0(root,"_centers.tsv"),key,exact,signs)
  side_check(paste0(label,"_libs"),paste0(root,"_central_libraries.tsv.gz"),
             c(key,"library"),traces,"contrast")
  print(new(paste0(root,"_centers.tsv"))[,.N,by=.(source,reported)])
  for (version in c("","_extra")) {
    prefix <- paste0(root,version)
    name <- paste0("29s19_",source,version)
    side_check(name,paste0(prefix,"_effects.tsv"),c(key,"region"),exact,signs)
    side_check(paste0(name,"_libs"),paste0(prefix,"_libraries.tsv.gz"),
              c(key,"region","library"),traces,"contrast")
    print(new(paste0(prefix,"_effects.tsv"))[,.N,by=.(source,reported)])
  }
}
