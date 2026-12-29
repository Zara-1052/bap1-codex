# 58_evoc/strand_values.R
# One coordinate order for all samples. Use [site, strand, field, sample],
# matching the decoder in 38 so each original count remains inspectable.
source("38_gene_contacts/strand_counts.R")
source("shared/precision.R")
evoc_root <- "58_evoc"
evoc_tables <- file.path(evoc_root,"tables")
evoc_request <- file.path(evoc_root,"request")
evoc_fields <- c("num_mc","num_hmc","num_modc","num_c","num_total")
evoc_forms <- c("T","M","H","untyped")
evoc_pools <- function() read.delim("45_acquisition/tables/libraries.tsv")
evoc_panel <- function() readRDS("56_direction/tables/em_panel.rds")
evoc_arrays <- function() readRDS(file.path(evoc_tables,"strands.rds"))
# A depth-zero strand is unavailable for a percentage, even if the other
# strand has many observations. One or several selected samples can enter.
strand_values <- function(counts,ids=dimnames(counts)[[4]]) {
  take <- function(name) {
    x <- counts[, ,name,ids,drop=FALSE]
    dim(x) <- c(dim(x)[1:2],length(ids))
    dimnames(x) <- list(NULL,c("plus","minus"),ids)
    x
  }
  total <- take("num_modc")
  methylated <- take("num_mc")
  hydroxymethylated <- take("num_hmc")
  untyped <- total-methylated-hydroxymethylated
  depth <- total+take("num_c")
  denominator <- depth
  denominator[depth==0] <- NA_integer_
  stopifnot(min(untyped)>=0,max(depth-take("num_total"))<=0)
  numerator <- list(T=total,M=methylated,H=hydroxymethylated,untyped=untyped)
  fractions <- lapply(numerator,function(x) 100*x/denominator)
  with(fractions,stopifnot(max(abs(T-M-H-untyped),na.rm=TRUE)<1e-9))
  list(depth=depth,total=take("num_total"),percent=fractions,counts=numerator)
}
