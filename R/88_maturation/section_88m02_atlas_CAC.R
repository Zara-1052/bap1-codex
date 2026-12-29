# 88_maturation/section_88m02_atlas_CAC.R
# Which laboratory CAC positions were measured in each mature reference class?
# Unit: one oriented mm10 CAC in the union of neighborhoods, within a nucleus or class.
# Inputs: 81a paired EM signals, 88m01 centers, 60b nucleus roster and cytosine tables.
# Outputs: sites/cac_lab.rds, sites/cac_<class>.rds and tables/atlas_cac_counts.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m02_atlas_CAC.R

source("60_composition/atlas.R")
source("88_maturation/maturation_sites.R")
panel <- load_mature("panel")
manifest <- read.delim("60_composition/tables/reference_provenance.tsv")
stopifnot(nrow(manifest)==391,!anyDuplicated(manifest$acc),!anyDuplicated(manifest$cell))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)
step <- 2^28

# 1. Keep genomic C on the plus strand or G for a minus-strand C.
# Do not shift or combine strands at a CAC. Encode chromosome above
# the 28 position bits for exact matching across all autosomes.
lab_sites <- function(i) {
  chrom <- mature_chrom[i]
  file <- file.path("81_joint_sites/noncg",paste0(chrom,".h5"))
  read <- function(k) read_h5(file,paste0("CAC/",k))
  pos <- read("p")
  stopifnot(all(diff(pos)>0),max(pos)<step)
  rows <- near_any(pos,panel$center[panel$chrom==chrom])
  cat(chrom,sum(rows),"paired CACs in selected neighborhoods\n")
  data.frame(key=i*step+pos[rows],ctrl=100*read("ctrl")[rows],mut=100*read("mut")[rows])
}
# Keep the HDF5 decoder in child processes, independent of the
# separate per-nucleus Parquet readers used below.
chunks <- parallel::mclapply(seq_along(mature_chrom),lab_sites,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(chunks,is.data.frame,TRUE)))
lab <- do.call(rbind,chunks)
keys <- lab$key
stopifnot(all(diff(keys)>0),min(lab[-1])>=0,max(lab[-1])<=100)
saveRDS(lab,file.path(mature_sites,"cac_lab.rds"))
cat(length(keys),"distinct paired CACs. First six positions\n")
print(head(lab))

# 2. Use a 256 bp bin only to avoid unnecessary lookups. Test the
# exact coordinate before adding a methylated observation or a read.
# Use a reconstructed ALLC where present, otherwise the retained
# per-nucleus table that 60b checked against the source manifest.
active <- rep(FALSE,20*step/256)
active[keys%/%256+1] <- TRUE
one_class <- function(category) {
  cells <- manifest[manifest$category==category,]
  counts <- matrix(0L,length(keys),2L,dimnames=list(NULL,c("m","n")))
  reports <- list()
  for (i in seq_len(nrow(cells))) {
    s <- cells[i,]
    file <- file.path(retained_allc,paste0(s$acc,".parquet"))
    if (hash_file(file)!=s$product_sha) stop("Nucleus checksum mismatch ",s$acc)
    d <- read_cell(s$acc)
    cac <- d[d$ctx %in% c(1L,3L),]
    stopifnot(nrow(cac)==s$cac,sum(cac$met)==s$mcac,sum(cac$cov)==s$cov_cac)
    z <- cac$ch*step+cac$pos
    shortlist <- which(active[z%/%256+1])
    j <- findInterval(z[shortlist],keys)
    ok <- j>0 & keys[pmax(1L,j)]==z[shortlist]
    id <- j[ok]
    values <- as.matrix(cac[shortlist[ok],c("met","cov")])
    # Multiple records at the same position contribute reads, not
    # multiple votes to the later mean across sites.
    reports[[i]] <- data.frame(acc=s$acc,category,observations=length(id),m=sum(values[,1]),n=sum(values[,2]))
    if (anyDuplicated(id)) {
      values <- rowsum(values,id,reorder=FALSE)
      id <- unique(id)
    }
    counts[id,] <- counts[id,,drop=FALSE]+values
    if (i%%10L==0) cat(category,i,"nuclei read\n")
  }
  stopifnot(max(counts)<65535,all(counts[,1]<=counts[,2]))
  saveRDS(counts,file.path(mature_sites,paste0("cac_",category,".rds")))
  cat(category,sum(counts[,2]>0),"positions observed\n")
  do.call(rbind,reports)
}
reports <- parallel::mclapply(mature_cells,one_class,mc.cores=workers,mc.preschedule=FALSE)
errors <- which(!vapply(reports,is.data.frame,TRUE))
if (length(errors)) stop(mature_cells[errors[1]]," ",reports[[errors[1]]])
counts <- do.call(rbind,reports)
stopifnot(setequal(counts$acc,manifest$acc))
write_precise(counts,file.path(mature_tables,"atlas_cac_counts.tsv"))
cat(nrow(counts),"nucleus records and",length(reports),"class count matrices in",mature_sites,"\n")
