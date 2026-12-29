# 45_acquisition/section_45h_signal_profiles.R
# Are gains focused at the window center, or broad across the flanks?
# Unit: a 500 bp DNA tile with complete 4 kb neighborhood and a chromatin mark.
# Inputs: 45a window geometry, 46c fragment grids, 45g library scaling.
# Outputs: 45_acquisition/profiles/{base,me1}/chr*.rds, tables/profile_support.tsv.
# Working directory: research/R
# Rscript 45_acquisition/section_45h_signal_profiles.R

source("shared/measurements.R")
source("45_acquisition/trajectories.R")
source("45_acquisition/window_signal.R")
tables <- "45_acquisition/tables"
grids <- "46_ring_dna/grids"
profiles <- "45_acquisition/profiles"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1)
samples <- read.delim("46_ring_dna/tables/fragment_counts.tsv",na.strings="NA")
extra <- c("ring","ring_extra","k4","atac","ac","k27","ub","full_ac","full_ub","me1")
autosomes <- paste0("chr",1:19)

# 1. Retain the precision of the normalization factors in 45g. The
# historical profiles read them from a twelve-significant-digit file.
with_scaling <- function(name) {
  meta <- samples[samples$set==name, ]
  scales <- read.delim(file.path(tables,paste0("scales_",name,".tsv")))
  main <- scales[scales$scope=="main", ]
  stopifnot(!anyDuplicated(main$sample))
  i <- match(meta$sample,main$sample)
  stopifnot(all(!is.na(i)==meta$included))
  for (field in c("TMM","TMMwsp"))
    meta[[field]] <- as.numeric(sprintf("%.12g",main[[field]][i]))
  meta
}
base <- with_scaling("base")
me1 <- with_scaling("me1")
print(table(base$mark,base$gt,base$included))

# 2. The 250 bp grid lets us count the central two bins and the middle
# four. Subtract those four bins from the surrounding sixteen for flanks.
grid_counts <- function(chr,start,meta) {
  mark <- unique(meta$mark)
  stopifnot(length(mark)==1L)
  methods <- if (mark %in% extra) c("unique","q30","proper") else "unique"
  counts <- lapply(meta$sample,function(sample) {
    grid <- readRDS(file.path(grids,sample,paste0(chr,".rds")))
    window_counts(grid,start,methods)
  })
  result <- array(unlist(counts,use.names=FALSE),dim=c(dim(counts[[1]]),nrow(meta)),
                  dimnames=c(dimnames(counts[[1]]),list(meta$sample)))
  result
}
first <- subset(base,mark=="k4")
example <- grid_counts("chr19",c(3080000L,3080500L),first)
print(example[,,"unique", ])
print(mark_summary(example,first))
# Contrast the zero-read example with low, positive signal in ten ac libraries.
adult_ac <- subset(base,mark=="ac")
low <- grid_counts("chr11",c(110503000L,110503500L),adult_ac)
print(low[, "near", "unique", ])
print(mark_summary(low,adult_ac)[c("ac_pool","ac_c","ac_d","ac_mean_log")])

# 3. Include every eligible DNA tile. No requirement on a chromatin peak
# enters this set. Overlapping marks can contribute to several questions.
measure_profiles <- function(chr) {
  x <- read_500(chr)
  region <- x[x$clean & x$wide & x$n>=5L,c("chrom","start")]
  records <- list()
  for (name in c("base","me1")) {
    meta <- if (name=="base") base else me1
    signals <- list()
    for (mark in unique(meta$mark)) {
      libraries <- meta[meta$mark==mark, ]
      raw <- grid_counts(chr,region$start,libraries)
      signals[[mark]] <- mark_summary(raw,libraries)
    }
    values <- dplyr::bind_cols(region,dplyr::bind_cols(signals))
    stopifnot(!anyNA(values),!anyDuplicated(names(values)))
    saveRDS(values,file.path(profiles,name,paste0(chr,".rds")),compress=FALSE)
    records[[name]] <- data.frame(chrom=chr,set=name,n=nrow(values),columns=ncol(values))
    cat(chr,name,nrow(values),"tiles,",ncol(values),"fields\n")
  }
  do.call(rbind,records)
}
for (name in c("base","me1")) dir.create(file.path(profiles,name),recursive=TRUE,showWarnings=FALSE)
support <- parallel::mclapply(autosomes,measure_profiles,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(support,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",support[[failed[1]]])
data.table::fwrite(do.call(rbind,support),file.path(tables,"profile_support.tsv"),sep="\t")
cat("Saved per-tile chromatin effects in",profiles,"\n")
