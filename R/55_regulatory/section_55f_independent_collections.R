# 55_regulatory/section_55f_independent_collections.R
# Can we nominate chromatin responses in separate laboratory collections?
# Unit: library by eligible mm10 500 bp DNA window, central 1 kb counts.
# Inputs: 46c fragment grids, 45g scales, 45h pooled profiles.
# Outputs: 55_regulatory/collections/chr*.rds and tables/collection_{sources,samples}.tsv
# Working directory: research/R
# Rscript 55_regulatory/section_55f_independent_collections.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("45_acquisition/window_signal.R")
source("shared/precision.R")
tables <- "55_regulatory/tables"
collections <- "55_regulatory/collections"
grids <- "46_ring_dna/grids"
profiles <- "45_acquisition/profiles/base"
dir.create(collections,recursive=TRUE,showWarnings=FALSE)
marks <- c("k4","ring","ac","atac")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
samples <- read.delim("46_ring_dna/tables/fragment_counts.tsv")
scales <- read.delim("45_acquisition/tables/scales_base.tsv")

# 1. Separate the earlier RING1B pair from the primary series. For each
# other mark use the earliest collection as one set. Applying a single
# calendar cutoff to every assay would group different experiments.
libraries <- samples %>% filter(set=="base",included,mark %in% c(marks,"ring_extra")) %>%
  left_join(filter(scales,scope=="main") %>% select(sample,TMM,TMMwsp),by="sample",relationship="one-to-one") %>%
  mutate(assigned=if_else(mark=="ring_extra","ring",mark)) %>%
  group_by(assigned) %>%
  mutate(half=if_else(if_else(assigned=="ring",mark=="ring_extra",collection==min(collection)),
                      "small","large")) %>% ungroup() %>% select(-assay) %>% as.data.frame()
design <- xtabs(~assigned+half+gt,libraries)
print(design)
stopifnot(all(design[,,"mut"]==design[,,"ctrl"]),all(design[marks,"small","ctrl"]==c(1,1,1,3)),
          all(design[marks,"large","mut"]==c(2,3,4,3)),!anyNA(libraries$TMM))
write_precise(libraries,file.path(tables,"collection_samples.tsv"))

# 2. Count the four central bins for each library. Normalize per million
# unique fragments across all autosomes before averaging by genotype.
# The comparison adds 0.25 CPM to each mean before taking the log2 ratio.
central_counts <- function(chr,start) {
  vapply(libraries$sample,function(id) {
    grid <- readRDS(file.path(grids,id,paste0(chr,".rds")))
    window_counts(grid,start,"unique")[,"near","unique"]
  },integer(length(start)))
}
counts <- central_counts("chr19",c(3080000L,3080500L))
first <- libraries$assigned=="k4" & libraries$half=="small"
cpms <- sweep(counts,2L,1e6/libraries$unique,"*")
print(counts[,first])
print(signal_change(cpms[,first,drop=FALSE],libraries$gt[first]=="mut"))

# 3. Re-estimate the pooled profiles as a check. Pooled RING1B retains
# the primary collection alone. The independent smaller and larger calls
# use each of the two series in turn, with their own read depths.
split_series <- function(chr) {
  panel <- readRDS(file.path(profiles,paste0(chr,".rds")))
  raw <- central_counts(chr,panel$start)
  stopifnot(min(raw)>=0)
  scaled <- sweep(raw,2L,1e6/libraries$unique,"*")
  mutant <- libraries$gt=="mut"
  output <- panel[c("chrom","start")]
  for (mark in marks) {
    main <- libraries$mark==mark
    merged <- signal_change(scaled[,main,drop=FALSE],mutant[main])
    d <- paste0(mark,"_d")
    n <- paste0(mark,"_pool")
    stopifnot(all(rowSums(raw[,main,drop=FALSE])==panel[[n]]),
              all(float32(merged$delta)==panel[[d]]),
              all(float32(merged$control)==panel[[paste0(mark,"_c")]]))
    for (half in c("small","large")) {
      keep <- libraries$assigned==mark & libraries$half==half
      estimate <- signal_change(scaled[,keep,drop=FALSE],mutant[keep])
      name <- paste(mark,half,sep="_")
      output[[name]] <- float32(estimate$delta)
      output[[paste0(name,"_base")]] <- float32(estimate$control)
      output[[paste0(name,"_pool")]] <- as.integer(rowSums(raw[,keep,drop=FALSE]))
      if (half=="small" || mark=="ring") {
        field <- if (mark!="ring") paste0(mark,"_d0") else if (half=="small") "ring_extra_d" else "ring_d"
        stopifnot(all(output[[name]]==panel[[field]]))
      }
    }
    output[c(d,n)] <- panel[c(d,n)]
  }
  path <- file.path(collections,paste0(chr,".rds"))
  saveRDS(output,path)
  cat(chr,nrow(output),"eligible positions\n")
  data.frame(chrom=chr,n=nrow(output),sha256=digest::digest(file=path,algo="sha256"),bytes=file.size(path))
}
parts <- parallel::mclapply(paste0("chr",1:19),split_series,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
support <- bind_rows(parts)
write_precise(support,file.path(tables,"collection_sources.tsv"))
cat("Saved",sum(support$n),"windows in",collections,"\n")
