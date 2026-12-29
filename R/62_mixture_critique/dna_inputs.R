# 62_mixture_critique/dna_inputs.R
# Coordinates are zero-based mm10. The selected grid is ordered by
# chromosome number then forward-strand C, followed by strand if present.
source("shared/formats.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
direction <- Sys.getenv("DNA_DIRECTION","56_direction")
out <- Sys.getenv("DNA_REVIEW_TABLES","62_mixture_critique/tables")
autosomes <- paste0("chr",1:19)
screens <- c("11","12","21","22")
sexes <- c("female","male")
seven <- c("Granule","Purkinje","Golgi","MLI","MLI_Cdh22","Bergmann","Oligo")
twelve <- c(seven,"Astro","Endo","OPC","PLI","VLMC")
donors <- c("ctrl_3139","mut_3391","ctrl_3200","mut_3201")
data.table::setDTthreads(1L)
sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
direction_file <- function(stem) {
  rds <- file.path(direction,paste0(stem,".rds"))
  if (file.exists(rds)) return(rds)
  npz <- file.path(direction,paste0(stem,".npz"))
  if (!file.exists(npz)) stop("Missing direction input ",stem," in ",direction)
  npz
}
read_direction <- function(stem,fields=NULL) {
  file <- direction_file(stem)
  if (endsWith(file,".npz")) return(read_npz(file,fields))
  d <- readRDS(file)
  if (is.null(fields)) return(d)
  if (!all(fields %in% names(d))) stop("Missing fields in ",file)
  d[fields]
}

# In P12 the replicate number is a suffix, while adult numbering uses
# collection batch. Return one-based column indices in female/male order.
library_columns <- function(libraries,stage,replicate,condition) {
  d <- libraries[libraries$stage==stage & libraries$rep==replicate &
                 libraries$condition==condition,]
  stopifnot(nrow(d)==2L,setequal(d$sex,sexes))
  d$offset[match(sexes,d$sex)]+1L
}
screen_pools <- function(libraries,code,stage,condition,held=TRUE) {
  digit <- if (stage=="P12") 1L else 2L
  replicate <- as.integer(substr(code,digit,digit))
  if (held) replicate <- 3L-replicate
  library_columns(libraries,stage,replicate,condition)
}
measured_percent <- function(modified,depth) {
  stopifnot(all(modified>=0 & modified<=depth))
  value <- 100*modified/depth
  value[depth==0] <- NA_real_
  value
}

# One vote per measurable dyad and then one vote per supported tile.
# Keep rows without support as NA so all alternative populations use
# exactly the same one-based row lookup throughout chapter 62.
window_means <- function(index,values,take=rep(TRUE,length(index))) {
  stopifnot(is.matrix(values),length(index)==nrow(values),length(take)==length(index),
            !anyNA(take),!is.unsorted(index))
  n <- tabulate(index[take],nbins=tail(index,1L))
  summed <- rowsum(values[take,,drop=FALSE],index[take],reorder=FALSE)
  stopifnot(all(as.integer(rownames(summed))==which(n>0)))
  means <- matrix(NA_real_,length(n),ncol(values),dimnames=list(NULL,colnames(values)))
  means[n>0,] <- summed/n[n>0]
  list(n=n,means=means)
}

# Each compact record encodes twice the zero-based dyad index plus
# the strand bit. Both strands can contribute to one dyad.
nucleus_counts <- function(accession) {
  d <- read_direction(file.path("atlas",accession),c("index","counts"))
  stopifnot(all(diff(d$index)>0),nrow(d$counts)==length(d$index),ncol(d$counts)==2L,
            all(d$counts[,2]>0 & d$counts[,1]>=0 & d$counts[,1]<=d$counts[,2]))
  list(index=as.integer(d$index%/%2L)+1L,strand=as.integer(d$index%%2L),counts=d$counts)
}
