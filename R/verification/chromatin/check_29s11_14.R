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
source("verification/chromatin/directions_29s.R")
source("29_sides/rna_effects.R")
folder <- Sys.getenv("BAP1_SIDE_ADJUST")
r <- readRDS(file.path(out,"paired_flank_rna.rds"))
centers <- record(folder,"centers.tsv")
d <- timing_cohort()
stopifnot(identical(centers$landmark,d$landmark),all(centers$start==d$center-2000L),all(centers$end==d$center+2001L))
for (band in c("local",bands)) {
  if (band=="local") {
    m <- r$centers
    stopifnot(identical(rownames(m),d$landmark),identical(colnames(m),rna_names))
  } else {
    y <- r$flanks[[band]]
    m <- do.call(cbind,lapply(seq_len(14L),function(i)cbind(y$left[,i],y$right[,i])))
  }
  values <- readBin(file.path(folder,paste0(band,".bin")),"double",n=length(m),endian="little")
  # Population counts are exact in 29w01. Check each effective-depth
  # conversion with a 1e-12 relative cap for printed depths.
  e <- abs(m-values)
  cat(band,length(m),"RNA cells, maximum error",max(e),"\n")
  stopifnot(all(e<=1e-12+1e-12*abs(values)),all((m>0)==(values>0)))
}
for (n in 5:19) {
  x <- chromosome_draws(paste0("chr",seq_len(n)),seed=878839L)
  y <- readBin(file.path(folder,paste0("side_draws_",n,".bin")),"integer",n=length(x),endian="little")
  stopifnot(all(x==y))
  cat(n,nrow(x),"side-evidence draws exact\n")
}
x <- new("adjustment_data.tsv.gz")
compare_tables("29s12_fields",x,record(folder,"adjustment.tsv.gz"),"landmark",names(x)[-1L],
               atol=1e-12,rtol=1e-12)
check_splits("side_adjusted","adjusted","29s12")
key <- c("scope","region")
side_check("29s12_weights","side_adjusted_weights.tsv.gz",c(key,"landmark"),signs=c("left","right"),rtol=0)
side_check("29s12_support","side_adjusted_support.tsv.gz",c(key,"split","driver","model","frac"),
           c("n_sites","used","right"),c("holdout","early"))
side_signs("29s12_support","side_adjusted_support.tsv.gz",c(key,"split"),"adult",
           function(d,q)d$scope=="full_K27")
side_check("29s12_groups","side_adjusted_groups.tsv",key,c("selected","n_sites","supported","tried"),
           c("k36_held","me3_p12"))
side_signs("29s12_groups","side_adjusted_groups.tsv",key,"me3_adult",function(d,q)d$scope=="full_K27")
side_check("29s12_variables","side_adjusted_variables.tsv",c(key,"field"),"n")
side_signs("29s12_variables","side_adjusted_variables.tsv",c(key,"field"),"difference",function(d,q)d$balanced)
limits <- c("low","high","unpaired_low","unpaired_high","chr_low","chr_high")
for (tag in c("between","within","adjusted")) {
  name <- paste0("window_rna_",tag)
  label <- paste0(if (tag=="between") "29s11_" else "29s13_",tag)
  key <- c(if (tag=="between") c("population","rule") else c("scope","assignment","region"),"measure")
  exact <- c("n","n0","positive_each","n_per_group")
  file <- paste0(name,".tsv")
  side_check(label,file,c(key,"libraries"),exact,limits)
  side_signs(label,file,c(key,"libraries"),"estimate",function(d,q) {
    if (tag!="adjusted") return(FALSE)
    d$measure=="meanlog" & d$libraries=="all" & d$scope %in% c("full","full_B2","full_K27","rna")
  })
  side_check(paste0(label,"_samples"),paste0(name,"_libraries.tsv.gz"),c(key,"library"),exact,"contrast")
}
key <- c("group","assign","where","min_cg","base","cohort")
for (tag in c("main","adjusted")) {
  file <- paste0("side_dna_resampled_",tag,".tsv.gz")
  side_check(paste0("29s14_",tag),file,key,c("n0","n","n_per_group"),c("estimate",limits))
}
a <- new("side_dna_effects.tsv.gz")[frac==.25 & match=="local"]
setnames(a,"scope","cohort")
b <- new("side_dna_resampled_main.tsv.gz")[group=="complete" & cohort!="adult_B2_minus_adult_B1"]
fields <- c("estimate","low","high","support")
compare_tables("29s14_vs10",b[,c(key,fields),with=FALSE],a[b,on=key][,c(key,fields),with=FALSE],key,fields,atol=1e-10)

