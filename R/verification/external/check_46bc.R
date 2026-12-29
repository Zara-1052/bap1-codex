# Rscript verification/external/check_46bc.R
# Exact file identities, summit counts and every cell of the 250 bp grid.
# Re-read the independently tabulated H2AK119ub landmark counts as well.
source("verification/core/compare.R")
source("shared/formats.R")
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
original <- "../investigations"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)
meta <- read_tsv("46_ring_dna/tables/fragment_counts.tsv")
summits <- readRDS("46_ring_dna/tables/peaks.rds")
grids <- "46_ring_dna/grids"
old <- function(folder,fn) {
  x <- read_tsv(file.path(original,folder,"results",fn))
  # The me1-only table has exclusively calendar dates. Convert its inferred
  # IDate to ISO text before combining with marks having named batches.
  if ("collection" %in% names(x)) x$collection <- as.character(x$collection)
  x
}
acq <- rbind(old("acquisition","counts_base.tsv"),old("acquisition","counts_me1.tsv"))
valley <- rbind(old("valleys","fragments_base.tsv"),old("valleys","fragments_me1.tsv"))
ring <- old("ring_dna","ring_fragments.tsv")
methods <- c("proper","q30","unique","short","nucleosomal","long")
fields <- c("sample","name","mark","stage","collection","gt","age","sex","assembly","file","source",
            methods,"set","included")
checks <- list(compare_tables(meta[fields],acq[fields],"library_inputs"))
vfields <- c(setdiff(fields,c("mark","set","included")),"assay")
checks$valley <- compare_tables(meta[!startsWith(meta$mark,"ring"),vfields],valley[vfields],"summit_libraries","sample")
check_sample <- function(j) {
  sample <- meta$sample[j]
  stopifnot(sample==acq$sample[j])
  grid_path <- file.path(root,"acquisition/reads",acq$filename[j])
  stopifnot(digest::digest(file=grid_path,algo="sha256")==acq$sha256[j])
  nr <- 0L
  for (k in 1:19) {
    x <- readRDS(file.path(grids,sample,paste0("chr",k,".rds")))
    y <- as.matrix(read_parquet(grid_path,row_groups=k-1L))
    stopifnot(identical(colnames(x),colnames(y)),all(dim(x)==dim(y)))
    if (!all(x==y)) {
      bad <- which(x!=y,arr.ind=TRUE)[1, ]
      stop(sample," chr",k," bin ",bad[1]-1L," ",colnames(x)[bad[2]])
    }
    nr <- nr+nrow(x)
  }
  query <- readRDS(file.path("46_ring_dna/counts",paste0(sample,".rds")))
  secondary <- 0L
  if (startsWith(meta$mark[j],"ring")) {
    path <- file.path(root,"ring_dna/ring_reads",paste0(sample,".parquet"))
    row <- ring[ring$sample==sample, ]
    stopifnot(row$dest==digest::digest(file=path,algo="sha256"))
    reference <- read_parquet(path)
    query$id <- paste(query$panel,query$row,sep="_")
    second <- read_parquet(file.path(root,"polycomb/raw_counts",paste0(sample,".parquet")))
    stopifnot(!anyDuplicated(second$landmark))
    at <- match(query$id,second$landmark)
    support <- which(!is.na(at) & query$panel=="ub")
    for (i in 1:3) for (method in 1:3) {
      first <- paste(methods[method],c(200,500,2000)[i],sep="_")
      other <- paste(c("all","map30","unique")[method],c("core","near","local")[i],sep="_")
      stopifnot(all(query[[first]][support]==second[[other]][at[support]]))
    }
    secondary <- 9L*length(support)
    stopifnot(row$n_verified==secondary)
  } else {
    path <- file.path(root,"valleys/raw",paste0(sample,"_lab.parquet"))
    stopifnot(valley$product[match(sample,valley$sample)]==digest::digest(file=path,algo="sha256"))
    reference <- read_parquet(path)
  }
  ev <- compare_tables(query[names(reference)],reference,sample)
  cat(sample,nr,"bins,",nrow(query),"summits,",secondary,"independent checks\n")
  list(summary=data.frame(sample,bins=nr,grid_cells=6*nr,summit_rows=nrow(query),
        summit_cells=18*nrow(query),secondary),ev=ev)
}
# Initialize the binary codecs only after forking. Each worker checks a
# sequence of complete libraries and never reads their full grids at once.
results <- parallel::mclapply(seq_len(nrow(meta)),check_sample,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop("See ",results[[bad[1]]])
summary <- do.call(rbind,lapply(results,"[[","summary"))
print(colSums(summary[-1]))
data.table::fwrite(summary,"verification/external/46c_grid.tsv",sep="\t")
save_comparison(do.call(rbind,c(checks,lapply(results,"[[","ev"))),"verification/external/46bc.tsv")
