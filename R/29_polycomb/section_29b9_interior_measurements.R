# 29_polycomb/section_29b9_interior_measurements.R
# How do the same signals behave in disjoint and more distant gene interiors?
# Unit    one eligible vM25 gene and one non-overlapping set of internal 1 kb tiles
# Inputs  29a4 memberships, 03b tile measurements and 29b4 early alternative heights
# Outputs 29_polycomb/tables/interior/interior.rds and the early mark alternatives by gene
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b9_interior_measurements.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("29_polycomb/landmark_signals.R")
source("29_polycomb/early_signal_sets.R")
out <- "29_polycomb/tables/interior"
genes <- m25()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
changed <- unique(changed_ids$track)
tile_updates <- setNames(lapply(changed,function(id)
  readRDS(file.path(identity_dir,paste0("tiles_",id,".rds")))),changed)

# 29b9.1  Sum usable tiles per gene and restore CpG weighting ----
# Use one row per tile in each definition. Both avoid the central
# H2AK119ub windows. Distant also excludes regions near ATAC, H3K27ac
# and CpG islands. Gaps in individual genes remain gaps in the means.
one_interior <- function(chr) {
  membership <- readRDS(file.path(out,paste0(chr,".rds")))
  values <- as.data.table(read_tiles(chr))
  g <- genes[chrom==chr]
  members <- match(membership$ensembl,g$ensembl)
  stopifnot(!anyNA(members),all(values$start[membership$tile+1L]==membership$start))
  # The early alternatives differ only at these original 50 bp heights.
  altered <- character()
  for (track in changed) {
    tile <- tile_updates[[track]][[chr]]
    stopifnot(all(tile[,"recorded"]==values[[track]]))
    for (version in setdiff(colnames(tile),"recorded")) {
      name <- paste0(version,"_",track)
      values[,(name):=tile[,version]]
      altered <- c(altered,name)
    }
  }
  signals <- c(histone_fields,altered)
  results <- list()
  for (definition in c("disjoint","distant")) {
    keep <- membership[[definition]]
    ids <- members[keep]
    i <- membership$tile[keep]+1L
    dna <- as.matrix(values[i,dna_fields,with=FALSE])
    dna[!is.finite(dna)] <- 0
    tracks <- as.matrix(values[i,signals,with=FALSE])
    full <- cbind(tiles=1,nref=values$nref[i],ncg=values$ncg[i],tracks,dna*values$ncg[i])
    total <- rowsum(full,ids,reorder=TRUE)
    index <- as.integer(rownames(total))
    n <- total[,"tiles"]
    sites <- total[,"ncg"]
    measurement <- float32(cbind(total[,signals,drop=FALSE]/n,
                            total[,dna_fields,drop=FALSE]/ifelse(sites>0,sites,NA_real_)))
    x <- as.data.table(measurement)
    # The lab saved these individual means at binary32 before computing
    # genotype summaries. Restore that step for each alternative too.
    histones <- mark_means(x)
    fractions <- dna_means(x)
    coordinates <- g[index,.(chrom,ensembl,name,start,end)]
    coordinates[,c("tiles","nref","ncg","definition"):=list(as.integer(n),
                     as.integer(total[,"nref"]),as.integer(sites),definition)]
    panel <- cbind(coordinates,histones,fractions,x[,c(histone_fields,dna_fields),with=FALSE])
    alternatives <- identity_comparison(x,panel,paste(chr,definition,sep="_"))
    results[[definition]] <- list(panel=panel,alternatives=alternatives)
  }
  cat(chr,sum(membership$disjoint),"disjoint and",sum(membership$distant),"distant tiles\n")
  results
}

# 29b9.2  Preserve both definitions for genes that support both ----
# An interior panel key therefore includes definition as well as gene.
pieces <- parallel::mclapply(autos,one_interior,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(autos[bad[1]]," ",pieces[[bad[1]]])
parts <- do.call(c,pieces)
interior <- rbindlist(lapply(parts,"[[","panel"))
stopifnot(!anyDuplicated(interior,by=c("definition","ensembl")))
print(interior[,.(genes=.N,n5=sum(tiles>=5),tiles=sum(tiles),ncg=sum(ncg)),by=definition])
print(head(interior[,.(definition,ensembl,name,tiles,ncg,me3_d,k36me2_d,hmc_d)]))
saveRDS(interior,file.path(out,"interior.rds"))
for (version in early_versions) {
  variant <- rbindlist(lapply(parts,function(p) cbind(p$panel[,.(ensembl,definition)],p$alternatives$options[[version]])))
  saveRDS(variant,file.path(out,paste0(version,"_interior.rds")))
}
write_precise(rbindlist(lapply(parts,function(p) p$alternatives$changes)),file.path(out,"interior_identity.tsv"))
cat("Saved full measurements for",nrow(interior),"gene-definition records in",out,"\n")
