# 29_takei/section_29t09_granule_spots.R
# Do the two published granule clusters contribute different DNA spot profiles?
# Units are the nucleus and its 200 kb regional measurements in one replicate.
# Inputs are the labels and mRNA values in 29t01–03 and 29t08, the retained
# fields and the independent all-granule check in 29t04.
# Outputs are tables/granule_rep{1,2}.rds, *_cells.tsv.gz and *_summary.tsv.
# Working directory is research/R
# Rscript 29_takei/section_29t09_granule_spots.R

library(data.table)
setDTthreads(4L)
source("29_takei/regional_summary.R")
source("shared/decimal_input.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
fields <- fread(file.path(out,"fields.tsv"))
singlets <- readRDS(file.path(out,"singlets.rds"))
loci <- readRDS(file.path(out,"loci.rds"))
bins <- readRDS(file.path(out,"bins.rds"))
granule <- as.data.table(tsv_decimal(file.path(out,"granule_mrna.tsv.gz")))
cell_fields <- c("cellID","rep","fov","leiden","nuc_volume(um3)","n_positive","total_signal")
tracks <- c(primary_channels,position_fields)
stopifnot(!anyDuplicated(granule,by=identity_fields))

# 29t09.1  Separate the two labels within each field ----
# The 29t04 all-spot definition includes unclustered allele assignments.
# Keep the same spots. Cells are now weighted separately within each
# granule subgroup, using double-precision weights in this sensitivity.
granule_field <- function(path,all_cells,metadata,loci,bins) {
  x <- field_positions(path,all_cells,loci,bins)
  all_rows <- which(x$leiden %in% 0:1)
  stopifnot(setequal(x$cellID[all_rows],metadata$cellID),
            all(metadata$leiden[match(x$cellID[all_rows],metadata$cellID)]==x$leiden[all_rows]))
  use <- all_rows[x$bin_number[all_rows]>=0L]
  group <- x$bin_number[use]+1L+x$leiden[use]*nrow(bins)
  w <- cell_weights(group,x$cellID[use],2L*nrow(bins))
  observed <- copy(metadata[,..cell_fields])
  observed[,spots:=tabulate(match(x$cellID[all_rows],cellID),.N)]
  covered <- x[use,.(usable=.N,bins=uniqueN(bin_number)),by=cellID]
  observed[,usable:=covered$usable[match(cellID,covered$cellID)]]
  observed[,bins:=covered$bins[match(cellID,covered$cellID)]]
  stopifnot(!anyNA(observed),all(observed$bins<=observed$usable))
  for (k in primary_channels) {
    y <- read_parquet(path,k)[[k]][use]
    medians <- data.table(cell=x$cellID[use],value=y)[,.(m=median(value)),by=cell]
    observed[,(paste0("median__",k)):=float32(medians$m[match(cellID,medians$cell)])]
  }
  cat(basename(path),nrow(observed),"granule cells,",length(use),"usable spots\n")
  list(file=path,take=use,group=group,weight=w$weight,cells=w$cells,metadata=observed)
}

# 29t09.2  Compare raw medians, spot means and equal-cell means ----
for (r in 1:2) {
  roster <- fields[rep==r]
  sample <- paste0("granule_rep",r)
  design <- vector("list",nrow(roster))
  for (i in seq_len(nrow(roster))) {
    f <- roster$fov[i]
    path <- file.path(study,"spots",roster$file[i])
    design[[i]] <- granule_field(path,singlets[rep==r & fov==f],granule[rep==r & fov==f],loci,bins)
  }
  cells <- rbindlist(lapply(design,"[[","metadata"))
  cell_path <- file.path(out,paste0(sample,"_cells.tsv.gz"))
  write_precise(cells,cell_path)
  print(cells[,.(n=.N,spots=median(spots),bins=median(bins),breadth=median(n_positive)),by=.(fov,leiden)])
  grid <- rbindlist(lapply(0:1,function(cluster) {
    bins[,.(bin_id,chrom,start,end,complete,autosome,rep=r,leiden=cluster)]
  }))
  layout <- regional_layout(design,grid)
  group <- layout$group
  n <- layout$spots
  nc <- layout$cells
  observations <- list(spots=n,cells=nc)

  # Both cluster labels should reconstruct the merged counts. Check
  # reconstructed threshold numerators as well as denominators.
  reference <- readRDS(file.path(out,paste0("replicate_",r,".rds")))
  reference <- reference[reference$cell_type=="Granule",]
  combined <- function(v) rowSums(matrix(v,ncol=2L))
  stopifnot(identical(reference$bin_id,bins$bin_id),
            all(combined(n)==reference$spots),all(combined(nc)==reference$cells))
  for (k in tracks) {
    y <- field_values(layout$fields,k)
    stopifnot(all(is.finite(y)))
    statistics <- regional_marker(y,k,layout)
    observations[[k]] <- statistics[[k]]
    observations[[paste0("mean__",k)]] <- proportion(weight_by_region(y,group,nrow(grid)),n)
    weighted <- weight_by_region(layout$weights*y,group,nrow(grid))
    observations[[paste0("equal_mean__",k)]] <- proportion(weighted,nc)
    if (k %in% primary_channels) {
      hits <- y>1.5
      flag <- paste0("above__",k)
      observations[[flag]] <- statistics[[flag]]
      weighted_hits <- weight_by_region(layout$weights[hits],group[hits],nrow(grid))
      observations[[paste0("equal_cell__",k)]] <- proportion(weighted_hits,nc)
      restored <- proportion(combined(tabulate(group[hits],nrow(grid))),reference$spots)
      stopifnot(isTRUE(all.equal(restored,reference[[flag]],tolerance=1e-10)))
    }
    if (k=="n_per_dist(um)") for (distance in distances) {
      for (key in paste0(c("under_","equal_"),distance)) {
        observations[[key]] <- statistics[[key]]
        stopifnot(all(combined(statistics[[key]])==reference[[key]]))
      }
    }
    cat(sample,k,sum(n>0),"regional estimates\n")
  }
  grouped <- cbind(grid,as.data.table(observations))
  path <- file.path(out,paste0(sample,".rds"))
  saveRDS(grouped,path)
  summary <- data.table(path=path,rep=r,n=nrow(grouped),fields=nrow(roster),n_cells=nrow(cells),
                        n_spots=sum(n),sha=sha256(path),source=sha256(file.path(out,"fields.tsv")),
                        labels=sha256(file.path(out,"granule_mrna.tsv.gz")),
                        script=sha256("29_takei/section_29t09_granule_spots.R"))
  write_precise(summary,file.path(out,paste0(sample,"_summary.tsv")))
  cat("Saved",nrow(grouped),"regional profiles in",path,"\n")
}

