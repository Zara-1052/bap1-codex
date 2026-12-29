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
source("shared/measurements.R")
out <- "29_raw/tables/precision"
# Every panel position, biological label, integer count, depth,
# eligibility decision and test family has to agree exactly. The
# decimal handoff for the historical Fold/FDR was %.10g. Check
# each binary32 source change after recovering its stored type.
for (age in c("early","adult")) {
  prefix <- paste0("raw_",age,"_")
  name <- paste0(prefix,"samples.tsv")
  compare_tables(paste0("29r10_",age),new(name),old(name),"key")
  manifest <- new(paste0(prefix,"manifest.tsv"))
  archived <- old(paste0(prefix,"manifest.tsv"))
  keys <- basename(archived$file)
  stopifnot(identical(keys,manifest$file),identical(archived$n,manifest$n))
  SHA <- function(p) unname(vapply(p,function(f) digest::digest(file=f,algo="sha256"),""))
  stopifnot(identical(SHA(file.path(out,keys)),manifest$sha256),
            identical(SHA(archived$file),archived$sha256))
  for (name in keys) {
    a <- new(name)
    b <- if (grepl("background",name)) record(file.path(retained,"raw_models"),name) else old(name)
    key <- if ("landmark" %in% names(a)) "landmark" else c("chrom","start","end")
    stopifnot(nrow(a)==manifest$n[match(name,keys)])
    for (column in key) stopifnot(identical(a[[column]],b[[column]]))
    if ("me3_d" %in% names(a)) b[,c("me3_d","e_me3_d"):=list(float32(me3_d),float32(e_me3_d))]
    numerical <- intersect(names(a),c("Fold","FDR"))
    compare_tables(paste0("29r11_",sub("[.]tsv[.]gz$","",name)),a,b,key,numerical,
            atol=0,rtol=2e-13,thresholds=list(FDR=.05,Fold=0))
  }
  # Same edgeR version, matching input and computation order.
  # The precision model passes the original R write.table digits
  # to the interaction model and keeps exact normalizations in RDS.
  for (label in c("normalization","thresholds")) {
    name <- paste0(prefix,label,".tsv")
    key <- if (label=="normalization") c("mode","key") else c("mode","reference","quantile")
    compare_tables(paste0("29r12_",age,"_",label),new(name),old(name),key)
  }
  print(new(paste0(age,"_measured_libraries.tsv"))[,.(stage,sample,map30,unique,queries,background)])
}
