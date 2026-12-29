source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_me1_prediction/assay_inputs.R")
out <- prediction_root
root <- Sys.getenv("BAP1_MP_REPLAY")
# Original fitted model columns were printed to 15 digits prior
# to joining. Allow 1e-10 absolute plus 1e-12 relative for all
# normalized numeric terms. Require exact masks and ID membership.
for (phase in phases) {
  path <- if (phase=="initial") reference else file.path(root,phase)
  name <- paste0("me1_gene_",phase,"_features.tsv.gz")
  x <- new(name)
  y <- record(path,name)
  stopifnot(identical(x$id,y$id),identical(names(x),names(y)))
  real <- names(y)[vapply(y,is.double,TRUE)]
  continuous <- setdiff(real,c("start","end","center","start10","end10","tss","evoC_end","gene_bp","retained_bp",
         "parts","NR","NM","n_tx","min_overlap"))
  thresholds <- list(min_overlap=.8,q_adult=.05,q_me1=.05,early_q=.05,adult_q=.05,p12_RNA_ctrl=log2(100.5))
  compare_tables(paste0("29mp02_",phase),x,y,"id",continuous,1e-10,1e-12,thresholds)
  b <- block_features(phase)
  prev <- record(path,paste0("me1_within_",phase,"_data.tsv.gz"))
  stopifnot(identical(b$block,prev$block))
  compare_tables(paste0("29mp02_blocks_",phase),b,prev,"block",names(prev)[vapply(prev,is.double,TRUE)],2e-12)
}
# The expanded me1 orientation shares verified 29c16 selection
# code. Compare now to fresh source execution from the ub replay.
path <- file.path(root,"all")
out <- file.path(study_tables,"extension")
prefix <- "me1_within_all_"
id <- c("mode","area","nomination","match","baseline")
check <- function(suffix,key,fields,abs,rel=0,chars=character()) {
  name <- paste0(prefix,suffix)
  x <- new(name,chars=chars)
  y <- record(path,name,chars=chars)
  if (is.function(fields)) fields <- fields(y)
  compare_tables(paste0("29mp02_",sub("[.].*","",suffix)),x,y,key,fields,abs,rel)
}
check("depth.tsv",c("mode","key","assay","area"),c("mean","p10","p90"),2e-12)
check("weights.tsv.gz",c(id,"id"),"weight",1e-10)
check("support.tsv",id,function(t)setdiff(names(t),c(id,"n","n5","median_distance","tie_high","tie_low",
     grep("_(positive|negative|zero)$",names(t),value=TRUE))),1e-8,1e-10)
check("unsupported.tsv",id,character(),0)
key <- c(id,"measure","readout")
check("samples.tsv.gz",c(key,"key"),c("high_signal","low_signal","log_contrast"),2e-9,1e-10,"collection")
check("effects.tsv",key,function(t)setdiff(names(t),c(key,"n_per_condition")),2e-9,1e-10)
x <- merge(new(paste0(prefix,"effects.tsv")),record(path,paste0(prefix,"effects.tsv")),by=key)
delta <- list()
for (name in c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high")) {
  a <- x[[paste0(name,".x")]]
  b <- x[[paste0(name,".y")]]
  i <- which(sign(a)!=sign(b))
  if (length(i)) delta[[name]] <- cbind(x[i,..key],field=name,R=a[i],source=b[i])
}
changes <- rbindlist(delta)
if (nrow(changes)) {
  print(changes[,.(n=.N,largest=max(abs(R-source))),by=field])
  write_precise(changes,"verification/chromatin/29mp02_signs.tsv")
}
cat("Checked complete measurement panels and within-gene extension.\n")
