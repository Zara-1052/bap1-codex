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
source("29_coding/library_contrasts.R")
archive <- reference
models <- readRDS(file.path(study_tables,"coding_group_models.rds"))
# Use the same numerical bounds as 29s on shared fitted weights and
# the 29c13 six-parts-in-1e15 limit for the original edgeR tables.
for (mark in names(models)) {
  extension <- mark=="ub"
  reference <- if (extension) Sys.getenv("BAP1_UB_REPLAY") else archive
  out <- if (extension) file.path(study_tables,"extension") else study_tables
  stem <- paste0("coding_",mark,"_")
  tag <- paste0("29c29_",mark)
  key <- c("mark","group","mode","summary")
  counts <- c("n","upper_n","lower_n","df","rep")
  side_check(paste0(tag,"_groups"),paste0(stem,"groups.tsv"),key,counts,
        c("estimate","low","high","welch_low","welch_high","chr_low","chr_high"))
  side_check(paste0(tag,"_samples"),paste0(stem,"samples.tsv.gz"),c(key,"sample"),counts,"contrast")
  info <- old(paste0(stem,"libraries.tsv"))
  x <- models[[mark]]$x
  stopifnot(identical(rownames(x),info$key),all(x[,"comparison"]==as.integer(info$condition!=info$condition[1L])))
  if ("male" %in% colnames(x)) stopifnot(all(x[,"male"]==as.integer(info$sex=="male")))
  expected <- 1*outer(as.character(info$collection),sort(unique(as.character(info$collection))),"==")
  stopifnot(all(x[,seq_len(ncol(expected)),drop=FALSE]==expected))
}
reference <- Sys.getenv("BAP1_UB_REPLAY")
out <- file.path(study_tables,"extension")
for (file in c("overview.tsv","offsets.tsv","models.tsv.gz")) {
  name <- paste0("coding_ub_",file)
  x <- new(name)
  y <- old(name)
  unrounded <- as.data.table(readRDS(file.path(reference,paste0(name,".rds"))))
  key <- intersect(c("model","id","key"),names(x))
  continuous <- intersect(c("median","dispersion","shrinkage","ql","df_min","df_median",
                              "depth","logFC","p","q"),names(x))
  tag <- paste0("29ub_",sub("[.].*","",file))
  compare_tables(tag,x,y,key,continuous,rtol=6e-15,thresholds=list(logFC=0,q=.05))
  compare_tables(paste0(tag,"_unrounded"),x,unrounded,key,continuous,rtol=3e-16,
                thresholds=list(logFC=0,q=.05))
}
file <- "coding_ub_subsets.tsv"
compare_tables("29ub_subsets",new(file),old(file),c("mark","group"),
    c("median","mean","q10","q90","rho_adult","rho_early","rho_age"),atol=2e-11)
file <- "coding_ub_examples.tsv"
real <- c("fraction","min_overlap","Fold","FDR","minimum_reciprocal10","baseMean",
        "early_lfc","early_se","early_q","adult_lfc","adult_se","adult_q","interaction_lfc","interaction_se",
        "interaction_q","logFC","p","q")
compare_tables("29ub_examples",new(file),old(file),"id",real,atol=2e-11,thresholds=list(logFC=0,q=.05))

