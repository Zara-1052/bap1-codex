# 56_direction/section_56e_atlas_strands.R
# Are the two strand calls observed within the same nucleus or only after pooling nuclei?
# Unit: one retained CpG strand in an individual normal cerebellar nucleus.
# Inputs: 56c selected sites, 60a manifest, 60b available parses, 60d grid and 60e class counts.
# Outputs: 56_direction/atlas/{accession,category_half}.rds and tables/atlas_{counts,classes}.tsv
# Working directory: research/R
# Rscript 56_direction/section_56e_atlas_strands.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/selected_sites.R")
source("60_composition/atlas.R")
folder <- "56_direction/atlas"
tables <- "56_direction/tables"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
manifest <- read.delim("60_composition/tables/reference_manifest.tsv")
source_info <- read.delim("60_composition/tables/reference_provenance.tsv")
grid <- readRDS("60_composition/tables/atlas_grid.rds")
check_fields <- c("acc","cell","category","half")

# 1. Keep the preparation split fixed for all nuclei sharing a sample.
# An accession can contribute to only one primary class and one half.
cells <- inner_join(manifest,select(source_info,all_of(check_fields),cg,mcg,cov_cg,product_sha),
            by=check_fields,relationship="one-to-one") %>% arrange(category!="Granule")
stopifnot(nrow(cells)==nrow(manifest),!anyDuplicated(cells$acc),n_distinct(cells$category)==12,
          all(vapply(split(cells$half,cells$Sample),n_distinct,0L)==1L))
print(table(cells$category,cells$half))
keys <- unlist(lapply(autosomes,function(chr) {
  selected <- read_selected(chr)
  selected$chrom*grid$step+selected$pos
}),use.names=FALSE)
stopifnot(min(diff(keys))>=2,grid$step==2^28)
ix <- match(keys,grid$reference)
target <- grid$slot[ix]
stopifnot(!anyNA(target),all(diff(target)>0))

# 2. A reverse call at G maps to the preceding base. Encode plus as
# 2 times the zero-based dyad row and minus as the following integer.
# Recover raw ALLC records where retained, otherwise start at the
# earlier per-nucleus cytosine product verified in chapter 60.
read_nucleus <- function(j) {
  row <- cells[j, ]
  path <- file.path(retained_allc,paste0(row$acc,".parquet"))
  stopifnot(hash_file(path)==row$product_sha)
  raw <- read_cell(row$acc)
  cg <- raw[raw$ctx %in% c(0L,2L), ]
  negative <- cg$ctx%/%2L
  stopifnot(nrow(cg)==row$cg,sum(cg$met)==row$mcg,sum(cg$cov)==row$cov_cg,setequal(negative,0:1))
  position <- cg$ch*grid$step+cg$pos-negative
  found <- match(position,keys)
  valid <- which(!is.na(found))
  encoded <- 2L*(found[valid]-1L)+negative[valid]
  counts <- as.matrix(cg[valid,c("met","cov")])
  storage.mode(counts) <- "integer"
  stopifnot(!anyDuplicated(encoded),all(counts[,1]>=0 & counts[,1]<=counts[,2]),min(counts[,2])>0)
  order <- order(encoded,method="radix")
  index <- encoded[order]
  path <- file.path(folder,paste0(row$acc,".rds"))
  saveRDS(list(index=index,counts=counts[order, ,drop=FALSE]),path)
  if (j%%10L==1L) cat(j,row$acc,length(index),"contributing strands\n")
  data.frame(cell=row$cell,category=row$category,acc=row$acc,sample=row$Sample,half=row$half,
     region=row$CEMBARegion,cluster=row$CellGroup,positions=length(index),
     pairs=sum(diff(index%/%2L)==0L),coverage=sum(counts[,2]),bytes=file.size(path),sha256=hash_file(path))
}
extract_set <- function(indices) {
  pa <- reticulate::import("pyarrow",convert=FALSE)
  pa$set_cpu_count(1L)
  pa$set_io_thread_count(1L)
  lapply(indices,read_nucleus)
}
sets <- split(seq_len(nrow(cells)),rep(seq_len(workers),length.out=nrow(cells)))
parts <- parallel::mclapply(sets,extract_set,mc.cores=workers)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
entries <- bind_rows(unlist(parts,recursive=FALSE,use.names=FALSE))
entries <- entries[match(cells$acc,entries$acc), ]
write_precise(entries,file.path(tables,"atlas_counts.tsv"))

# 3. Accumulate first by category and split, keeping the strand axis.
# Compare its strand sum to each earlier 60e dyad. Paired here includes
# opposite strands from different nuclei. Same-nucleus is a separate sum.
pool_half <- function(d) {
  name <- d$category[1]
  half <- d$half[1]
  pooled <- matrix(0L,2L*length(keys),2L)
  for (j in seq_len(nrow(d))) {
    record <- readRDS(file.path(folder,paste0(d$acc[j],".rds")))
    i <- record$index+1L
    stopifnot(!anyDuplicated(i),length(i)==d$positions[j])
    pooled[i, ] <- pooled[i, ]+record$counts
  }
  counts <- aperm(array(pooled,c(2,length(keys),2)),c(2,1,3))
  base <- paste0(name,"_",half,".rds")
  prior <- readRDS(file.path("60_composition/counts",base))
  stopifnot(all(counts[,1, ]+counts[,2, ]==prior[target, ]))
  path <- file.path(folder,base)
  saveRDS(list(counts=counts),path)
  n <- counts[, ,2]
  cat(name,half,nrow(d),"nuclei,",sum(rowSums(n>0)==2),"paired positions\n")
  data.frame(category=name,half,n_cells=nrow(d),same_nucleus=sum(d$pairs),
      either=sum(rowSums(n>0)>0),paired=sum(rowSums(n>0)==2),bytes=file.size(path),sha256=hash_file(path))
}
groups <- split(entries,paste(entries$category,entries$half))
classes <- parallel::mclapply(groups,pool_half,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(classes,is.data.frame,TRUE))
if (length(bad)) stop(classes[[bad[1]]])
write_precise(bind_rows(classes),file.path(tables,"atlas_classes.tsv"))
cat("Saved",nrow(entries),"nuclei and",length(classes),"class halves in",folder,"\n")
