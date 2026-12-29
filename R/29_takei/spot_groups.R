# 29_takei/spot_groups.R
# Preserve the order of retained observations within each field. Fitting
# several channel profiles does not change a spot's identity or weight.
source("29_takei/spatial_inputs.R")
source("shared/measurements.R")

# A regional table includes combinations with no observed spots.
profile_grid <- function(bins) {
  rbindlist(lapply(unname(ensemble),function(kind) {
    regions <- copy(bins[,..region_keys])
    regions[,cell_type:=kind]
  }))
}

# Match the data file's zero-based locus indices to independent 25 kb
# labels. A probe outside the regional panel receives bin number -1.
field_positions <- function(path,local_cells,loci,bins) {
  keep <- c(identity_fields,"leiden","locus_index","bin_number","dbscan_ldp_nbr_allele")
  x <- as.data.table(read_parquet(path,keep))
  stopifnot(uniqueN(local_cells,by="cellID")==nrow(local_cells),
            all(x$rep==local_cells$rep[1L]),all(x$fov==local_cells$fov[1L]),
            setequal(x$cellID,local_cells$cellID))
  assignment <- match(x$cellID,local_cells$cellID)
  stopifnot(all(x$leiden==local_cells$leiden[assignment]))
  bins_for_loci <- match(loci$bin_id,bins$bin_id,nomatch=0L)-1L
  stopifnot(all(x$locus_index>=0 & x$locus_index<nrow(loci)))
  bin <- bins_for_loci[1L+x$locus_index]
  if (any(bin!=x$bin_number)) {
    print(x[which(bin!=x$bin_number)[1L]])
    stop("The first mismatched spot is shown above")
  }
  cluster <- match(local_cells$cell_type,unname(ensemble))
  x[,type_index:=cluster[assignment]]
  # One-based group numbers refer to rows of profile_grid().
  x[,region:=1L+bin+(type_index-1L)*nrow(bins)]
  x[bin_number<0L,region:=NA_integer_]
  x
}

# A nucleus seen k times in one region contributes k spots to the
# ordinary average and k × 1/k to the alternative, equal-cell average.
# Derive the weights within a field to prevent cell-number collisions.
cell_weights <- function(label,cell_id,n_groups,single=FALSE) {
  cell_bin <- label+n_groups*as.double(cell_id)
  distinct <- !duplicated(cell_bin)
  number <- match(cell_bin,cell_bin[distinct])
  times <- tabulate(number)
  weights <- 1/times[number]
  if (single) weights <- float32(weights)
  cells <- tabulate(label[distinct],nbins=n_groups)
  stopifnot(all(abs(sum(weights)-sum(cells)) < if (single) 1 else 1e-6))
  list(weight=weights,cells=cells)
}

# Keep only spots in one of the five profiles with a known 200 kb label.
# The all-spot release stores the reciprocal multiplicity as float32.
field_design <- function(path,local_cells,loci,bins) {
  x <- field_positions(path,local_cells,loci,bins)
  selected <- which(!is.na(x$region))
  labels <- x$region[selected]
  w <- cell_weights(labels,x$cellID[selected],length(ensemble)*nrow(bins),single=TRUE)
  list(file=path,rep=local_cells$rep[1L],fov=local_cells$fov[1L],
       take=selected,group=labels,weight=w$weight,cells=w$cells)
}

# Read one marker at a time. The offsets select exactly the same spot
# rows that were used to calculate the weights and cell counts.
field_values <- function(design,marker) {
  unlist(lapply(design,function(field)
    read_parquet(field$file,marker)[[marker]][field$take]),use.names=FALSE)
}

# Sum weights without removing empty groups from the output.
weight_by_region <- function(weight,group,n_groups) {
  result <- numeric(n_groups)
  if (length(group)) {
    total <- rowsum(weight,group,reorder=FALSE)
    result[as.integer(rownames(total))] <- total[,1L]
  }
  result
}

