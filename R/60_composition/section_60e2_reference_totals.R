# 60_composition/section_60e2_reference_totals.R
# Does splitting granule cells by dissection or group preserve every observed count?
# Unit    A sampled nucleus within one primary or secondary reference grouping
# Inputs  60a manifest, 60d assignments, 60e cell totals
# Outputs 60_composition/tables/{reference_counts,reference_provenance,source_availability}.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60e2_reference_totals.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/atlas.R")
out <- "60_composition/tables"
count_dir <- "60_composition/counts"
manifest <- read.delim(file.path(out,"reference_manifest.tsv"))
assignment <- read.delim(file.path(out,"reference_assignments.tsv"))

# 60e2.1  Keep the nested retrieval stages traceable
# Only the first sampled cell per class retains an original ALLC file here.
# Source hashes and prefilter counts for the other nuclei are from their
# original provenance records. All 391 filtered products were checked.
sources <- list()
for (category in cell_types) {
  for (half in 0:1) {
    file <- paste0(category,"_",half,"_sources.tsv")
    sources[[file]] <- read.delim(file.path(count_dir,file))
  }
}
inputs <- bind_rows(sources)
stopifnot(!anyDuplicated(inputs$acc),setequal(manifest$acc,inputs$acc))
inputs <- inputs[match(manifest$acc,inputs$acc), ]
stopifnot(identical(inputs$cell,manifest$cell),identical(inputs$category,manifest$category),all(inputs$half == manifest$half))
print(count(inputs,source))
readr::write_tsv(select(inputs,acc,cell,category,half,source,checked_chr1),
                 file.path(out,"source_availability.tsv"),num_threads = 1)
provenance <- select(inputs,-source,-checked_chr1)
readr::write_tsv(provenance,file.path(out,"reference_provenance.tsv"),num_threads = 1)
for (n in c(3L,120L,178L,238L,298L,355L)) {
  filename <- if (n == 3) "reference_first.tsv" else paste0("reference_first_",n,".tsv")
  readr::write_tsv(head(provenance,n),file.path(out,filename),num_threads = 1)
}

# 60e2.2  Check both Granule subdivisions on the same source accessions
# The additional labels are alternative partitions. Include the Granule
# counts only once in the twelve-class totals.
rows <- list()
for (category in sort(categories,method = "radix")) {
  for (half in 0:1) {
    d <- read.delim(file.path(count_dir,paste0(category,"_",half,".tsv")))
    expected <- assignment$acc[assignment$category == category & assignment$half == half]
    if (!identical(d$acc,expected)) stop("Cell order changed for ",category," half ",half)
    rows[[length(rows)+1L]] <- d
  }
}
counts <- bind_rows(rows)
totals <- counts %>% group_by(category) %>% summarise(cells = n(),across(c(n_all,n_common,m,n),sum),.groups = "drop")
print(totals)
sum_for <- function(groups) colSums(totals[totals$category %in% groups,-1])
stopifnot(all(sum_for("Granule") == sum_for(granule_regions)),all(sum_for("Granule") == sum_for(granule_groups)),
          sum_for(cell_types)[["cells"]] == nrow(manifest))
print(sum_for(cell_types))
readr::write_tsv(counts,file.path(out,"reference_counts.tsv"),num_threads = 1)
readr::write_tsv(totals,file.path(out,"class_totals.tsv"),num_threads = 1)
cat("Saved provenance and class totals to",out,"\n")
