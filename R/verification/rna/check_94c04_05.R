# Rscript verification/rna/check_94c04_05.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
source("94_chipseeker/categories.R")
sets <- read_summary("region_sets.tsv")
info <- read_summary("membership.tsv")
original <- data.table::fread(file.path(main,"annotated.tsv.gz"),data.table=FALSE,
      na.strings="",sep="\t",quote="",colClasses=c(geneId="character"))
features <- read_frame(file.path(earlier,"models/feature_labels.parquet"))
stopifnot(identical(as.numeric(features$uid),as.numeric(original$uid)),
          identical(as.numeric(features$tss),as.numeric(original$tss)))
checks <- list()
position <- 0L
for (id in sets$id) for (tss in windows) {
  q <- info[info$id==id & info$tss==tss,]
  i <- seq.int(position+1L,position+q$returned)
  position <- max(i)
  name <- paste(id,tss)
  annotated <- readRDS(annotation_path(id,tss))
  checks[[name]] <- check_chip(name,annotated$rows,original[i,],tol=0)
  dropped <- setdiff(seq.int(q$first,q$last),original$uid[i])
  stopifnot(identical(as.integer(dropped),as.integer(annotated$omitted$uid)))
  d <- readRDS(labeled_path(id,tss))
  tag <- paste(name,"category")
  checks[[tag]] <- check_chip(tag,d,features[i,],tol=0)
  cat(id,tss,nrow(d),"returned",length(dropped),"omitted\n")
}
stopifnot(position==nrow(original))
checks$agreement <- check_chip("full workbook agreement",read_summary("reproduction.tsv"),
             read_ref("reproduction.tsv"),keys=c("label","tss"))
mismatch <- "reproduction_mismatches_tss1000.tsv"
stopifnot(nrow(read_summary(mismatch))==0L,nrow(read_ref(mismatch))==0L)
manifest <- read_summary("specifications.tsv")
stopifnot(nrow(manifest)==158L)
finish_chip(checks,"04_05")
