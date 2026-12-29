# 46_ring_dna/section_46j_chromatin.R
# Do the main RING1B libraries and the earlier pair agree at a summit?
# Unit: lab summit, assayed mark and window, with a separate RING fragment check.
# Inputs: 46a summit panels, 46c counts and depths, 02a labels and 03b tracks.
# Outputs: 46_ring_dna/tables/{chromatin.rds,ring_raw_directions.tsv}
# Working directory: research/R
# Rscript 46_ring_dna/section_46j_chromatin.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"peaks.rds"))
ring <- read.delim(file.path(tables,"fragment_counts.tsv")) %>% filter(mark %in% c("ring","ring_extra"))
marks <- c("ub","me3","ac","k36me2","atac","ring","z","zac","zub","gst")
tracks <- primary_tracks() %>% filter((stage=="adult" & mark %in% marks) |
                                      (stage=="P12" & mark %in% c("ub","me3","ac")))
widths <- c(core=200L,near=500L,local=2000L)
data.table::setDTthreads(2L)

# The original solver sometimes took a different final step after
# rounding at 1e-15. Keep the historical log2 and column-major row
# reduction for the matched analyses. These are numerical primitives.
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)
library_mean <- function(x) array_from_file(np$mean(np$asfortranarray(x),axis=1L))
log_base2 <- function(x) array_from_file(np$log2(np$array(x)))

# 1. Recover count rows for both experiments. The extra pair may not
# represent independent donors. It never contributes to the primary mean.
read_ring <- function(id) {
  x <- readRDS(file.path("46_ring_dna/counts",paste0(id,".rds")))
  stopifnot(all(x$row==sites$row),all(x$panel==sites$panel),all(x$center==sites$center))
  x
}
measurements <- setNames(lapply(ring$sample,read_ring),ring$sample)
print(ring[c("sample","gt","collection","proper","q30","unique")])
example <- vapply(measurements,function(x) x$unique_500[1],numeric(1))
print(data.frame(sample=ring$sample,unique=example,cpm=example*1e6/ring$unique))

# 2. Positive separation means every mutant exceeds every control. Compare
# that stringent sign with the sign of the log2 ratio of the mean CPMs.
raw <- diagnostics <- list()
for (method in c("proper","q30","unique")) for (window in names(widths)) {
  field <- paste0(method,"_",widths[[window]])
  counts <- vapply(measurements,function(x) as.numeric(x[[field]]),numeric(nrow(sites)))
  cpm <- sweep(counts*1e6,2,ring[[method]],"/")
  for (role in unique(ring$collection)) {
    label <- paste(method,window,role,sep="_")
    ctrl <- cpm[,ring$collection==role & ring$gt=="ctrl",drop=FALSE]
    mut <- cpm[,ring$collection==role & ring$gt=="mut",drop=FALSE]
    stopifnot(identical(dim(ctrl),dim(mut)))
    a <- library_mean(ctrl)
    b <- library_mean(mut)
    ratio <- log_base2((b+.25)/(a+.25))
    lowest <- function(x) do.call(pmin,unname(as.list(as.data.frame(x))))
    highest <- function(x) do.call(pmax,unname(as.list(as.data.frame(x))))
    strict <- ifelse(lowest(mut)>highest(ctrl),1L,ifelse(highest(mut)<lowest(ctrl),-1L,0L))
    raw[[paste0(label,"_c")]] <- log_base2(a+.25)
    raw[[paste0(label,"_d")]] <- ratio
    raw[[paste0(label,"_strict")]] <- strict
    diagnostics[[label]] <- sites %>% transmute(panel,direction,m=b,c=a,change=ratio,separation=strict) %>%
      group_by(panel,direction) %>% summarise(method=method,window=window,role=role,n=n(),
        m=mean(m),c=mean(c),mean=mean(change),higher=sum(change>0),strictly_higher=sum(separation>0),.groups="drop")
  }
}
directions <- bind_rows(diagnostics)
print(filter(directions,method=="unique",window=="near",direction=="gain"))
write_precise(directions,file.path(tables,"ring_raw_directions.tsv"))

# 3. In the normalized track panels, the d measure averages log2(signal+1)
# within genotype. The r measure logs the ratio after averaging and adding
# 0.25. Both are needed for the earlier sensitivity work.
track_signals <- function(window) {
  rows <- lapply(c("ring","ub"),function(name) {
    target <- sites[sites$panel==name, ]
    panel <- read_panel(name,window)
    at <- match(target$row,panel$row)
    stopifnot(!anyDuplicated(panel$row),all(panel$chrom[at]==target$chrom),
              all(panel$center[at]==target$center))
    panel[at,c("chrom","center","nref",tracks$track)]
  })
  x <- bind_rows(rows)
  stopifnot(all(x$center==sites$center))
  signals <- list(nref=x$nref)
  groups <- split(tracks,paste(tracks$stage,tracks$mark,sep="_"))
  for (name in names(groups)) {
    meta <- groups[[name]]
    control <- as.matrix(x[meta$track[meta$condition=="ctrl"]])
    mutant <- as.matrix(x[meta$track[meta$condition=="mut"]])
    stopifnot(identical(dim(control),dim(mutant)),ncol(control)>=3L)
    baseline <- library_mean(log_base2(control+1))
    signals[[paste0(name,"_c")]] <- baseline
    signals[[paste0(name,"_d")]] <- library_mean(log_base2(mutant+1))-baseline
    signals[[paste0(name,"_r")]] <- log_base2((library_mean(mutant)+.25)/(library_mean(control)+.25))
    if (meta$stage[1]=="P12" || meta$mark[1] %in% c("ac","ub","atac","me3")) {
      j <- seq_len(ncol(control))
      # Preserve the original last-two-column split, which need not
      # coincide with a biological collection date. See chapter 20.
      subsets <- list(head(j,-2),tail(j,2))
      for (k in 1:2) {
        keep <- subsets[[k]]
        prefix <- paste0(name,"_",k-1L,"_")
        first <- library_mean(log_base2(control[,keep,drop=FALSE]+1))
        signals[[paste0(prefix,"c")]] <- first
        signals[[paste0(prefix,"d")]] <- library_mean(log_base2(mutant[,keep,drop=FALSE]+1))-first
      }
    }
  }
  setNames(as.data.frame(signals),paste0(window,"_",names(signals)))
}
chromatin <- bind_cols(sites[c("panel","row","chrom","center")],as.data.frame(raw),
                       bind_cols(lapply(names(widths),track_signals)))
saveRDS(chromatin,file.path(tables,"chromatin.rds"))
cat(nrow(chromatin),"summits measured under",ncol(chromatin)-4,"definitions in",tables,"\n")
