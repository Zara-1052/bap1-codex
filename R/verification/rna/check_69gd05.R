# verification/rna/check_69gd05.R
# Rscript verification/rna/check_69gd05.R from research/R in mariner_env
source("shared/formats.R")
source("shared/precision.R")
source("shared/geo_records.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
root <- "69_granule_dna"
tables <- file.path(root,"tables")
panels <- file.path(root,"panels")
archive <- file.path(work,"retained/granule_dna/panels")
references <- "../investigations/granule_dna/results"
replay <- Sys.getenv("GRANULE_COUNTS_REPLAY","verification/rna/iterations/granule/aggregation")
direction <- read.delim("../investigations/direction/results/common.tsv")
phases <- c("first_three","first_six","all")
records <- choices <- list()

# Compare every assembly key, every candidate and retained observation
# fingerprint, and the original per-rule summaries in their native order.
for (phase in phases) {
  file <- function(key) paste0(key,"_",phase,".tsv")
  replay_file <- function(key) file.path(replay,"results",file(key))
  ref <- if (phase=="first_six") file.path(replay,"results") else references
  for (field in c("raw_inputs","support","counts")) {
    stopifnot(file_sha(file.path(ref,file(field)))==file_sha(replay_file(field)))
  }
  stopifnot(file_sha(file.path(tables,file("raw_inputs")))==file_sha(replay_file("raw_inputs")))
  flags <- read.delim(file.path(tables,file("choices")))
  expected <- read.delim(replay_file("choices"))
  support <- read.delim(file.path(tables,file("support")))
  summary <- read.delim(replay_file("support"))
  for (pair in list(list(flags,expected),list(support,summary))) {
    a <- pair[[1]]
    b <- pair[[2]]
    stopifnot(identical(names(a),names(b)),nrow(a)==nrow(b))
    bad <- which(rowSums(a!=b)>0)
    if (length(bad)) {
      print(rbind(a[bad[1],],b[bad[1],]))
      stop(phase," different selection")
    }
  }
  choices[[phase]] <- data.frame(phase,summary[c("chrom","stage","chem","rule","all_target_events",
    "selected_raw","unique_calls")],event_stream_exact=TRUE,eligible_ids_exact=TRUE,kept_ids_exact=TRUE,
    all_summary_fields_exact=TRUE)
}

# The additional first_six option is checked only against a redirected
# source replay. The two recorded stages use their archived products.
for (chr in paste0("chr",1:19)) {
  name <- paste0(chr,".npz")
  file <- file.path(work,"retained/direction/selected",name)
  stopifnot(file_sha(file)==direction$sha256[direction$chrom==chr])
  fields <- c("pos","code","shift","grid","region","chrom","masks")
  ref <- read_npz(file,c(fields,"labels"))
  frame <- readRDS(file.path(panels,"targets",paste0(chr,".rds")))
  for (key in fields) stopifnot(identical(unname(frame[[key]]),unname(ref[[key]])))
  stopifnot(identical(colnames(frame$masks),ref$labels))
  for (phase in phases) {
    manifest <- paste0("counts_",phase,".tsv")
    product <- read.delim(file.path(tables,manifest))
    expected <- read.delim(file.path(replay,"results",manifest))
    path <- file.path(if (phase=="first_six") file.path(replay,"panels") else archive,phase,name)
    actual_path <- file.path(panels,phase,paste0(chr,".rds"))
    stopifnot(file_sha(path)==expected$sha256[expected$chrom==chr],
              file_sha(actual_path)==product$sha256[product$chrom==chr])
    x <- read_npz(path)
    y <- readRDS(actual_path)
    assay <- paste(x$levels[,1],x$levels[,2],sep="_")
    stopifnot(identical(dimnames(y)[[1]],x$rules),identical(dimnames(y)[[3]],assay),
              identical(x$site,frame$pos),identical(x$meth,unname(frame$meth)),identical(dim(y),dim(x$counts)))
    if (!identical(x$counts,unname(y))) {
      i <- which(x$counts!=y,arr.ind=TRUE)[1,]
      print(i)
      stop(chr," ",phase," at site ",x$site[i[2]])
    }
    records[[length(records)+1L]] <- data.frame(chrom=chr,phase,sites=length(x$site),count_cells=length(y),
        observed=sum(y["main",,,,]),methbase_cells=length(x$meth),labels=length(x$rules),
        site_grid_exact=TRUE,scores_and_masks_exact=TRUE,methbase_exact=TRUE,all_counts_exact=TRUE,
        archived=phase!="first_six")
  }
  cat(chr,"all counts and positions exact\n")
}
detail <- do.call(rbind,records)
print(aggregate(cbind(sites,count_cells,observed,methbase_cells)~phase,detail,sum))
write_precise(detail,"verification/rna/69gd05.tsv")
write_precise(do.call(rbind,choices),"verification/rna/69gd05_choices.tsv.gz")
