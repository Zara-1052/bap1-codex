# 65_histones/04_overlap/section_65s_archive_settings.R
# Which peak sets and randomization functions belong to the earlier panels?
# Unit    One candidate run, archived S4 object and ordered comparison.
# Inputs  Four laboratory overlap archives, including both March objects,
#         and the installed regioneR and regioneReloaded packages.
# Outputs 65_histones/04_overlap/tables/{archive_settings.tsv,archive_cells.tsv,
#         archived_intervals.rds,archive_slots.rds,software.rds}.
# From research/R in R_env run
# Rscript 65_histones/04_overlap/section_65s_archive_settings.R

suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
root <- "/data2/rs_256/workdir/overlap/runs"
cases <- c(March="260304_randomizeregions",June="260623_K27ac_me3_K119ub_K4me3_ATAC",
           September_A="260924_Milo_H2AK119ub_crosswise",September_B="260928_Milo_H2AK119ub_crosswise")
data.table::setDTthreads(1L)

# 1. Preserve the actual count-once branch and prefix sampler source.
# Neither source inspection nor a package version tells us which
# historical result entered the submitted manuscript.
print(sessionInfo())
software <- list(version=vapply(c("regioneR","regioneReloaded"),function(x)
          as.character(packageVersion(x)),character(1)),count=deparse(regioneR::numOverlaps),
          randomize=deparse(get("randomizeFastWithNoOverlappingControl",asNamespace("regioneR"))),
          multiple=deparse(get("multiPermTest",asNamespace("regioneReloaded"))))
cat(software$count,sep="\n")
cat(software$randomize,sep="\n")
saveRDS(software,file.path(out,"software.rds"))

# 2. Three objects store a text representation of the complete Alist.
# Parse only the literal chromosome, run length, start and width
# vectors. Do not execute archived code or object constructors.
literal <- function(x) {
  if (is.atomic(x)) return(x)
  stopifnot(is.call(x),all(all.names(x) %in% c("c",":","structure","character")))
  eval(x,baseenv())
}
extract_ranges <- function(record) {
  obj <- as.list(record)
  chromosome <- as.list(obj$seqnames)
  interval <- as.list(obj$ranges)
  chr <- rep(as.character(literal(chromosome$values)),literal(chromosome$lengths))
  left <- literal(interval$start)-1L
  width <- literal(interval$width)
  stopifnot(length(chr)==length(left),length(chr)==length(width),all(width>0))
  data.frame(chrom=chr,start=left,end=left+width)
}
saved_sets <- function(lines) {
  if (length(lines)==1L && lines=="epi_regions") return(NULL)
  expr <- parse(text=lines,keep.source=FALSE)
  stopifnot(length(expr)==1L,identical(expr[[1]][[1]],as.name("list")))
  sets <- as.list(expr[[1]])[-1L]
  lapply(sets,extract_ranges)
}

# 3. The March workspace contains a pre-matrix and a matrix object.
# Load these into a separate environment. Preserve class metadata and
# stored data before comparing them with the exported CSV files.
read_archive <- function(alias) {
  dir <- file.path(root,cases[[alias]])
  if (alias=="March") {
    file <- file.path(dir,"epi_randomizeregions_results.RData")
    container <- new.env(parent=emptyenv())
    keys <- load(file,envir=container)
    objects <- mget(keys,envir=container)
  } else {
    file <- file.path(dir,paste0(cases[[alias]],"_permtest.rds"))
    objects <- list(permtest=readRDS(file))
  }
  md5 <- unname(tools::md5sum(file))
  settings <- slots <- list()
  for (name in names(objects)) {
    object <- objects[[name]]
    print(class(object))
    print(slotNames(object))
    str(object,max.level=2L,list.len=12L,vec.len=1L)
    p <- object@parameters
    str(p,max.level=2L,vec.len=3L,list.len=20L)
    print(head(object@multiOverlaps[[1]],3L))
    settings[[name]] <- data.frame(archive=alias,object=name,path=file,md5,
       class=class(object)[1],slots=paste(slotNames(object),collapse=";"),
       set_expression_lines=length(p$Alist),sampling=p$sampling,fraction=p$fraction,
       min_sampling=p$min_sampling,ranFUN=p$ranFUN,evFUN=p$evFUN,ntimes=p$ntimes,
       universe_null=is.null(p$universe),adj_pv_method=p$adj_pv_method,
       contrasts=length(object@multiOverlaps))
    slots[[name]] <- list(parameters=p,multi=object@multiOverlaps,matrix=object@matrix)
  }
  chosen <- if (alias=="March") objects$cw_mx_obj else objects$permtest
  sets <- saved_sets(chosen@parameters$Alist)
  multi <- chosen@multiOverlaps
  cells <- do.call(rbind,lapply(names(multi),function(query) {
    x <- multi[[query]]
    data.frame(archive=alias,source=query,target=x$name,n_query=x$n_regionA,n_target=x$n_regionB,
      overlaps=x$n_overlaps,mean=x$mean_perm_test,sd=x$sd_perm_test,standardized=x$z_score,
      normalized=x$norm_zscore,p=x$p_value,padj=x$adj.p_value)
  }))
  list(settings=do.call(rbind,settings),intervals=sets,cells=cells,slots=slots)
}
archives <- setNames(lapply(names(cases),read_archive),names(cases))
settings <- do.call(rbind,lapply(archives,"[[","settings"))
saved <- lapply(archives,"[[","intervals")
cells <- do.call(rbind,lapply(archives,"[[","cells"))
print(settings[c("archive","object","ranFUN","ntimes","contrasts")])
write_precise(settings,file.path(out,"archive_settings.tsv"))
write_precise(cells,file.path(out,"archive_cells.tsv"))
saveRDS(saved,file.path(out,"archived_intervals.rds"))
saveRDS(lapply(archives,"[[","slots"),file.path(out,"archive_slots.rds"))
cat("Saved",nrow(cells),"archived comparisons and all recoverable interval vectors in",out,"\n")
