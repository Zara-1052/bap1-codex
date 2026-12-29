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
source("verification/chromatin/three_marks.R")
# Precise integer assignments, model keys, chromosome support,
# threshold flags and failures. 1e-9 + 1e-10 proportional for
# overlapping weighted fits, t intervals and effective counts.
a <- c("population","reference","method")
b <- c("criterion","method")
t <- c("contrast","split","method")
rotation <- list(codes="landmark",combinations="code",assignments=c(a,"split"),
  unsupported=c(a,"split"),weights=c(a,"landmark"),support=a,
  rna=c(a,"library_set","arm","age"),rna_samples=c(a,"library_set","arm","public_name"),
  markers=c(a,"assay","area","scale"),marker_samples=c(a,"assay","area","scale","key"),events=c(a,"event"))
increment <- list(partitions=t,direct=c("contrast","split"),unsupported=t,support=b,weights=c(b,"landmark"),
  effects=c(b,"library_set","arm","age"),samples=c(b,"library_set","arm","public_name"),events=c(b,"event"))
discrete <- c("split","n_high","n_low","down_high","down_low","opposite","one_of_two","n","n_unique",
     "min_high","max_high","age_days","available","planned","adult_negative","age_negative",
     "adult_negative_after_omitting_any_one","high_all","high_events","low_all","low_events",
     "positive_draws","draws","high_chrom","low_chrom")
for (stage in c("rotation","increment")) {
  tests <- if (stage=="rotation") rotation else increment
  for (name in names(tests)) {
    gzip <- name %in% c("partitions","assignments","codes","weights","rna_samples","marker_samples","samples")
    file <- paste0("residue_",stage,"_",name,".tsv",if (gzip) ".gz" else "")
    z <- old(file)
    numeric <- setdiff(re_numeric(z),c(tests[[name]],discrete,grep("^n_(high|low)_",names(z),value=TRUE)))
    if (name=="codes") numeric <- character()
    if (name=="combinations") numeric <- "mean_RNA"
    limits <- list(estimate=0,low=0,high=0,chr_low=0,chr_high=0,unpaired_low=0,unpaired_high=0,
        score=0,higher=0,comparison=0,ratio=1,diff=0,ratio_low=1,ratio_high=1,upper_ess=15,lower_ess=15,
        max_weight=.15,adult=0,age=0,early=0,adult_largest=0)
    compare_tables(paste0("29re13_",stage,"_",name),new(file),z,tests[[name]],
                   numeric,1e-9,1e-10,thresholds=limits)
  }
}

# Inspect pre-pooling model weights captured from an independent
# source replay, including designs not reaching all 144 rotations.
individual <- file.path(replay,"individual")
x <- record(individual,"models.tsv")
table <- list(rotations=readRDS(file.path(out,"rotation_split_weights.rds")),
              increment=readRDS(file.path(out,"residue_increment_split_weights.rds")))
error <- rep(NA_real_,nrow(x))
for (i in seq_len(nrow(x))) {
  r <- x[i]
  name <- if (r$step=="rotations") paste(r$population,r$control,r$method,sep="/") else
                                    paste(r$control,r$method,sep="/")
  w <- table[[r$step]][[name]][[as.character(r$split)]]
  if (is.null(w)!=(!r$success)) stop("Support disagreement at ",i)
  if (!r$success) next
  path <- file.path(individual,paste0(r$index,".bin"))
  b <- matrix(readBin(path,"double",n=r$n*2L,endian="little"),ncol=2L)
  stopifnot(identical(dim(w),dim(b)),all((w>0)==(b>0)))
  error[i] <- max(abs(w-b))
}
x[,largest:=error]
print(x[,.(planned=.N,complete=sum(success),weight_cells=2*sum(n[success]),largest=max(largest,na.rm=TRUE)),by=step])
stopifnot(max(error,na.rm=TRUE)<1e-10)
write_precise(x,"verification/chromatin/29re13_all_partition_fits.tsv.gz")
