# 61_state_mixture/cell_profiles.R
# The sparse matrix has nonzero counts per nucleus and peak. Its row
# indices and cumulative column pointers are zero-based in storage.
read_differentiating_counts <- function(directory,peaks,cell_ids) {
  read_part <- function(file,size) {
    path <- file.path(directory,file)
    n <- file.size(path)/size
    stopifnot(n==as.integer(n))
    readBin(path,integer(),n=n,size=size,endian="little",signed=(size!=1L))
  }
  ptr <- read_part("diff_indptr.i4",4L)
  row <- read_part("diff_row.i4",4L)
  value <- read_part("diff_values.u1",1L)
  stopifnot(ptr[1]==0L,length(ptr)==length(cell_ids)+1L,tail(ptr,1L)==length(row),
            length(row)==length(value),min(value)>=1L,max(value)<=5L)
  counts <- methods::new("dgCMatrix",i=row,p=ptr,x=as.numeric(value),
    Dim=c(length(peaks),length(cell_ids)),Dimnames=list(peaks,cell_ids))
  methods::validObject(counts)
  counts
}

# Normalize each nucleus by its own distant insertion count before
# weighting. Accumulate only nonzeros, in source-column order, to avoid
# creating another complete peak × cell matrix.
weighted_cells <- function(signal,columns,weights,anchor) {
  stopifnot(length(columns)==nrow(weights))
  n <- nrow(signal)
  use <- seq_len(n) %in% anchor
  totals <- integer(n)
  profiles <- matrix(0,n,ncol(weights))
  depth <- integer(length(columns))
  for (j in seq_along(columns)) {
    cell <- columns[j]
    nz <- signal@p[cell]+seq_len(signal@p[cell+1L]-signal@p[cell])
    at <- signal@i[nz]+1L
    v <- signal@x[nz]
    stopifnot(!anyDuplicated(at))
    depth[j] <- as.integer(sum(v[use[at]]))
    if (depth[j]==0L) stop("No distant insertions in ",colnames(signal)[cell])
    totals[at] <- totals[at]+as.integer(v)
    for (k in which(weights[j,]>0)) {
      profiles[at,k] <- profiles[at,k]+v*(weights[j,k]/depth[j])
    }
  }
  stopifnot(max(abs(colSums(profiles[anchor,,drop=FALSE])-1))<1e-8)
  list(total=totals,depth=depth,profiles=profiles*length(anchor))
}
# Fetch all saved profiles in the same autosomal order as the site table.
normal_cell_profiles <- function(out,elements) {
  index <- read.delim(file.path(out,"cell_profiles.tsv"))
  profiles <- readRDS(file.path(out,"cell_profiles.rds"))
  anchor <- elements$away & elements$clear
  setNames(lapply(c("F","M"),function(sex) {
    i <- index$Sex==sex
    d <- index[i,]
    x <- profiles[elements$order+1L,i,drop=FALSE]
    colnames(x) <- ifelse(d$rule=="equal",d$level,paste0(d$level,"Q",d$rule))
    stopifnot(!anyDuplicated(colnames(x)),all(state_names %in% colnames(x)),min(x)>=0,
              max(abs(colMeans(x[anchor,])-1))<1e-9)
    x
  }),c("F","M"))
}
