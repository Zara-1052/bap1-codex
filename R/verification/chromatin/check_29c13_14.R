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
out <- "29_coding/tables"
# All contrasts were run in edgeR 4.4.0, including normalization and
# the original flat dispersion prior. Model outputs were written at
# fifteen significant digits. Keep the exact eligibility and threshold
# decisions and a 6e-15 relative bound on the original R exports.
effects <- new("coding_methyl_forms.tsv.gz")
prior <- old("coding_methyl_forms.tsv.gz")
continuous <- grep("(fraction|min_overlap|minimum_reciprocal10|Fold|FDR|_lfc|_se|_q|baseMean|^me1|^early$|^adult$|^q_|_ctrl_|_delta_|_mean_)",
                    names(prior),value=TRUE)
stopifnot(identical(effects$id,prior$id))
compare_tables("29c14_joint",effects,prior,"id",continuous,atol=2e-14,rtol=1e-12,
               thresholds=list(me1=0,early=0,adult=0,adult_lfc=0,q_adult=.05,q_me1=.05,q_early=.05))
for (mark in c("me1","adult","early","normal","ac")) {
  prefix <- paste0("coding_",mark,"_")
  records <- readRDS(file.path(out,paste0(prefix,"designs.rds")))
  for (file in c("overview.tsv","offsets.tsv","models.tsv.gz")) {
    name <- paste0(prefix,file)
    x <- new(name)
    y <- old(name)
    key <- intersect(c("model","id","key"),names(x))
    continuous <- intersect(c("median","dispersion","shrinkage","ql","df_min","df_median",
                              "depth","logFC","p","q"),names(x))
    compare_tables(paste0("29c13_",mark,"_",sub("[.].*","",file)),x,y,key,continuous,
                   rtol=6e-15,thresholds=list(logFC=0,q=.05))
  }
  eligibility <- new(paste0(prefix,"overview.tsv"))
  depth <- new(paste0(prefix,"libraries.tsv"))
  for (label in names(records)) {
    z <- records[[label]]
    stopifnot(length(z$excluded)==eligibility[model==label,n-fitted],
              identical(rownames(z$design),depth$key),tail(colnames(z$design),1L)=="group",
              all(z$design[,"group"]==rep(c(0L,1L),each=nrow(depth)/2L)))
  }
}
cat("Checked all 39 edgeR model specifications and joint chromosome-wide response records.\n")
