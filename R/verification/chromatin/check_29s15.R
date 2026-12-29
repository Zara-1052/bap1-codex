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
key <- c("region","assay","cohort","scheme")
endpoints <- c("low","high","unpaired_low","unpaired_high","chr_low","chr_high")
for (kind in c("plot","raw","additional")) {
  prefix <- paste0("conditional_",kind)
  id <- paste0("29s15_",kind)
  file <- paste0(prefix,".tsv.gz")
  side_check(id,file,key,c("n0","n","n_per_group","minus_original_n_per_group"),
   c(endpoints,paste0("minus_original_",endpoints),"minus_original_estimate"))
  side_signs(id,file,key,"estimate",function(d,q) {
    (d$assay=="RNA" & d$scheme %in% c("full","full_B2","full_K27","rna")) |
      (d$assay=="H3K27me3log_plot" & d$scheme=="full_K27" & d$cohort=="adult")
  })
  side_check(paste0(id,"_samples"),paste0(prefix,"_samples.tsv.gz"),c(key,"genotype","sample"),
             c("n0","n"),c("value","original","difference"))
  tab <- new(file)
  if (kind=="additional") {
    previous <- new("side_dna_resampled_adjusted.tsv.gz")[cohort=="adult" & min_cg==10L & where==assign]
    current <- tab[cohort=="pooled"]
    current[,base:=c("5mCG"="mc","5hmCG"="hmc","sum"="sum")[assay]]
    i <- previous[current,on=c("assign"="region","group"="scheme","base"),which=TRUE]
    stopifnot(!anyNA(i),!anyDuplicated(i),all(abs(previous$estimate[i]-current$estimate)<1e-7))
    previous <- new("window_rna_adjusted.tsv")[assignment==region & measure=="meanlog" & libraries=="all"]
    current <- tab[assay=="RNA"]
    i <- previous[current,on=c("region","scope"="scheme"),which=TRUE]
    stopifnot(!anyNA(i),!anyDuplicated(i),all(abs(previous$estimate[i]-current$estimate)<1e-7))
    cat("Previous DNA and RNA estimates recovered\n")
  } else {
    previous <- new(paste0("side_",kind,"_inference.tsv.gz"))[mode %in% c("plot","map30","mono","unique") &
          scope=="complete" & driver=="k36me2" & model=="local" & frac==.25 & where==region & measure=="ratio"]
    previous[,assay:=paste0("H3K27me3_",mode)]
    current <- tab[scheme=="complete" & cohort=="adult"]
    i <- current[previous,on=c("region","assay"),which=TRUE]
    stopifnot(!anyNA(i),!anyDuplicated(i),all(abs(previous$adult-current$estimate[i])<1e-7))
    cat("Earlier",kind,"comparisons recovered",length(i),"\n")
  }
}
