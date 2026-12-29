# 61_state_mixture/section_61c_pseudotime.R
# Does a broad annotation hide several stages along the normal granule trajectory?
# Unit: one nucleus assigned to one quarter of its own atlas type and library.
# Inputs: 61a states, 42a counts, atlas cell metadata and source matrix or retained quarters.
# Outputs: 61_state_mixture/tables/pseudotime.tsv, quarter_cells.tsv.gz, fine.rds.
# Working directory: research/R
# Rscript 61_state_mixture/section_61c_pseudotime.R

source("shared/precision.R")
source("61_state_mixture/states.R")
out <- "61_state_mixture/tables"
states <- read.delim(file.path(out,"states.tsv"))
counts <- readRDS("42_lineage/tables/counts.rds")
matrix_path <- file.path(atlas_files,"Mouse_Cereb_ATAC_CREs_SE.rds")
quarter_path <- file.path(stored_profiles,"fine.i4")
data.table::setDTthreads(1L)
cells <- data.table::fread(file.path(atlas_files,"Mouse_Cereb_ATAC_Cell_info.txt"),
  select=c("Cell","Lib","Sex","Dev_stage","Cell_type","Pseudotime_GC","nFrags",
           "TSSEnrichment","DoubletScore","NucleosomeRatio"),data.table=FALSE)
key <- paste(cells$Lib,cells$Cell_type,sep=":")
selected <- subset(states,state %in% c("P63mat","P14diff","P14mat"))

# 1. Sort separately in each library × type. Preserve source order within ties.
# These are four consecutive groups of approximately equal numbers of cells.
quarter_members <- function(id) {
  i <- which(key==id)
  stopifnot(length(i)==selected$n[selected$key_id==id],all(is.finite(cells$Pseudotime_GC[i])))
  sorted <- i[order(cells$Pseudotime_GC[i],i)]
  quarter <- ((seq_along(sorted)-1L)*4L)%/%length(sorted)+1L
  data.frame(id=id,row=sorted,Cell=cells$Cell[sorted],rank=seq_along(sorted),
             pseudotime=cells$Pseudotime_GC[sorted],quarter=quarter)
}
print(head(quarter_members(selected$key_id[1])))
membership <- do.call(rbind,lapply(selected$key_id,quarter_members))
print(with(membership,table(id,quarter)))
write_precise(membership,file.path(out,"quarter_cells.tsv.gz"))

# 2. The full matrix permits a fresh count and the same direct subset check.
# The retained matrix preserves counts but cannot establish which cells made each peak.
extract <- file.exists(matrix_path)
n_peak <- nrow(counts)
n_group <- 4L*nrow(selected)
if (extract) {
  se <- readRDS(matrix_path)
  signal <- SummarizedExperiment::assay(se,1L)
  stopifnot(inherits(signal,"dgCMatrix"),identical(rownames(signal),rownames(counts)),
            identical(colnames(signal),cells$Cell))
  fine <- matrix(0L,n_peak,n_group)
  set.seed(43115)
} else {
  stopifnot(file.size(quarter_path)==4*n_peak*n_group)
  fine <- matrix(readBin(quarter_path,integer(),n_peak*n_group,size=4L,endian="little"),n_peak)
  cat("Single-cell matrix unavailable. Using",quarter_path,"\n")
}

# Sum nonzero values at the zero-based row positions of the sparse column.
# A column pointer can be repeated if a nucleus contributes no insertion.
sparse_sum <- function(columns) {
  result <- integer(n_peak)
  for (i in columns) {
    j <- signal@p[i]+seq_len(signal@p[i+1L]-signal@p[i])
    rows <- signal@i[j]+1L
    stopifnot(!anyDuplicated(rows))
    result[rows] <- result[rows]+as.integer(signal@x[j])
  }
  result
}

# 3. Require the four quarters to reconstruct the unsplit signal at every peak.
summary_rows <- list()
for (j in seq_len(nrow(selected))) {
  s <- selected[j,]
  group <- which(membership$id==s$key_id)
  use <- 4L*(j-1L)+1:4
  for (k in 1:4) {
    ids <- membership$row[group[membership$quarter[group]==k]]
    if (extract) {
      fine[,use[k]] <- sparse_sum(ids)
      probes <- sample(ids,min(25L,length(ids)))
      stopifnot(all(sparse_sum(probes)==Matrix::rowSums(signal[,probes,drop=FALSE])))
    }
    d <- cells[ids,]
    summary_rows[[use[k]]] <- data.frame(level=s$state,Lib=s$Lib,Sex=s$Sex,key_id=s$key_id,
      quarter=k,n=length(ids),lower=min(d$Pseudotime_GC),average=mean(d$Pseudotime_GC),
      upper=max(d$Pseudotime_GC),fragments=mean(d$nFrags),tss=mean(d$TSSEnrichment),
      doublets=mean(d$DoubletScore),nucleosome=mean(d$NucleosomeRatio),access=sum(fine[,use[k]]))
  }
  total <- rowSums(fine[,use])
  stopifnot(all(total==counts[,s$key_id]),sum(total)==s$access_counts)
  cat(s$key_id, sum(total),"insertions across",length(total),"peaks\n")
}
quarters <- do.call(rbind,summary_rows)
print(head(quarters))
write_precise(quarters,file.path(out,"pseudotime.tsv"))
saveRDS(fine,file.path(out,"fine.rds"))
cat("Saved",ncol(fine),"quarter totals and labels to",out,"\n")
