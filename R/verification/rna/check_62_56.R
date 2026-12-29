# From research/R in mariner_env after 56c–e   Rscript verification/rna/check_62_56.R
source("verification/rna/mixture_tables.R")
old <- file.path(work,"retained/direction")
current <- "56_direction"
nuclei <- read62("atlas_counts.tsv","56_direction/tables")
classes <- read62("atlas_classes.tsv","56_direction/tables")
counts <- read62("common.tsv","56_direction/tables")
pilot <- read62("files_pilot.tsv","56_direction/tables")
compare_arrays <- function(stem,keys,expected) {
  path <- file.path(current,paste0(stem,".rds"))
  stopifnot(sha(path)==expected)
  new <- readRDS(path)
  previous <- read_npz(file.path(old,paste0(stem,".npz")),keys)
  if (!all(keys %in% names(new))) stop(stem," missing ",setdiff(keys,names(new))[1])
  do.call(rbind,lapply(keys,function(key) {
    x <- new[[key]]
    y <- previous[[key]]
    stopifnot(identical(dim(x),dim(y)),length(x)==length(y))
    differs <- xor(is.na(x),is.na(y)) | (!is.na(x) & !is.na(y) & x!=y)
    row <- data.frame(input=stem,field=key,n=length(x),missing=sum(is.na(x)),changed=sum(differs),
                      current=typeof(x),supplied=typeof(y))
    if (any(differs)) cat(stem,key,"first difference",which(differs)[1],"\n")
    row
  }))
}
result <- list()
for (i in seq_len(nrow(counts))) {
  stem <- file.path("selected",counts$chrom[i])
  result[[stem]] <- compare_arrays(stem,c("pos","grid","lab","he","depth","exact","nano","nano_main"),
                                    counts$sha256[i])
}
for (i in seq_len(nrow(pilot))) {
  stem <- pilot$sample[i]
  result[[stem]] <- compare_arrays(stem,autosomes,pilot$sha256[i])
}
for (i in seq_len(nrow(nuclei))) {
  stem <- file.path("atlas",nuclei$acc[i])
  result[[stem]] <- compare_arrays(stem,c("index","counts"),nuclei$sha256[i])
}
for (i in seq_len(nrow(classes))) {
  stem <- file.path("atlas",paste(classes$category[i],classes$half[i],sep="_"))
  result[[stem]] <- compare_arrays(stem,"counts",classes$sha256[i])
}
d <- do.call(rbind,result)
write_precise(d,"verification/rna/62_56_inputs.tsv")
print(aggregate(cbind(n,changed)~field,d,sum))
cat(length(result),"fresh inputs,",sum(d$n),"array entries\n")
stopifnot(!any(d$changed),length(result)==438L)
