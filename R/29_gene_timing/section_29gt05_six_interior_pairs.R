# 29_gene_timing/section_29gt05_six_interior_pairs.R
# Can H3K36me2 be measured away from all focal summits in every K36 pair?
# Unit    one protein-coding gene with at least one retained 1 kb interior tile
# Inputs  29a4 interior memberships, 29b9 five-pair measurements and 03b tile tracks
# Outputs 29_gene_timing/tables/ gene_interiors_k36.tsv.gz plus the historical nine-digit handoff
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt05_six_interior_pairs.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/timing_models.R")
out <- gene_root
interior <- "29_polycomb/tables/interior"
earlier <- readRDS(file.path(interior,"interior.rds"))[definition=="disjoint"]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29gt05.1  Reuse the earlier disjoint bases for all twelve samples ----
# Every tile fits inside exactly one gene, at least 2 kb from both
# ends. Each avoids the 4,001 bp windows of all valid gain or other
# H2AK119ub summits, as well as the shared masks and assembly gaps.
six_pairs <- function(chr) {
  members <- readRDS(file.path(interior,paste0(chr,".rds")))[disjoint==TRUE]
  tile <- as.data.table(read_tiles(chr))
  j <- members$tile+1L
  stopifnot(!anyDuplicated(j),all(tile$start[j]==members$start),all(tile$end[j]==members$end))
  y <- cbind(members[,.(ensembl)],tile[j,..k36_ids])
  summary <- y[,c(lapply(.SD,mean),list(tiles=.N)),by=ensembl,.SDcols=k36_ids]
  cat(chr,nrow(summary),"genes,",nrow(y),"interior tiles\n")
  summary
}
pieces <- parallel::mclapply(autos,six_pairs,mc.cores=workers)
bad <- which(!vapply(pieces,is.data.table,TRUE))
if (length(bad)) stop(autos[bad[1L]]," ",pieces[[bad[1L]]])
extended <- rbindlist(pieces)
stopifnot(!anyDuplicated(extended$ensembl),setequal(extended$ensembl,earlier$ensembl))

# 29gt05.2  Validate shared tracks and pass on only the missing fourth pair ----
# Keep all six pairs here. The next calculation retains the older
# ten means where available and adds only control 4 and mutant 4.
extended <- extended[match(earlier$ensembl,ensembl)]
shared <- intersect(k36_ids,names(earlier))
stopifnot(length(shared)==10L,all(extended$tiles==earlier$tiles))
v <- as.matrix(earlier[,..shared])
z <- as.matrix(extended[,..shared])
stopifnot(all(abs(v-z)<=1e-6+1e-5*abs(v)))
print(extended[1:3,.(ensembl,tiles,adult_k36me2_ctrl_main_4,adult_k36me2_mut_main_4)])
write_precise(extended,file.path(out,"gene_interiors_k36.tsv.gz"))
write_precise(extended,file.path(out,"gene_interiors_k36_9g.tsv.gz"),digits=9L)
cat("Saved K36 interior measurements for",nrow(extended),"genes in",out,"\n")
