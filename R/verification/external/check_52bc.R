# Rscript verification/external/check_52bc.R
# Require exact locus/pair identities, reference hashes, number of
# sites, chromosomes and supported rules. Allow 1e-10 absolute for
# element sums and differences and one printed step for each exchange.
# Compare all effects and interval signs independently.
source("shared/formats.R")
source("verification/core/compare.R")
source("52_neighbors/pair_measurements.R")
folder <- "52_neighbors"
ref <- "../investigations/dyads"
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/dyads/neighbors")
path <- file.path(folder,"tables")
a <- read_tsv(file.path(path,"nearby_inputs.tsv"))
b <- read_tsv(file.path(ref,"results/nearby_inputs.tsv"))
hash <- function(path) digest::digest(file=path,algo="sha256")
stopifnot(identical(a$chrom,b$chrom),
    all(a$code==hash(file.path(folder,"section_52b_neighbor_pairs.R"))),
    all(b$code==hash(file.path(ref,"neighbors.py"))),
    all(a$source==read_tsv(file.path(path,"sites_with_counts.tsv"))$sha256),
    all(b$source==read_tsv(file.path(ref,"results/sites_with_counts.tsv"))$sha256))
results <- list()
data.table::setDTthreads(2L)
for (i in seq_len(nrow(a))) {
  chr <- a$chrom[i]
  block <- file.path(folder,"pairs",chr)
  original <- file.path(packed,chr)
  stopifnot(hash(paste0(block,".rds"))==a$intervals[i],hash(paste0(block,".tsv.gz"))==a$sha[i],
            hash(paste0(block,"_pairs.rds"))==a$pairs[i],
            hash(paste0(original,".parquet"))==b$intervals[i],hash(paste0(original,".tsv.gz"))==b$sha[i])
  x <- readRDS(paste0(block,".rds"))
  y <- read_parquet(paste0(original,".parquet"))
  results[[chr]] <- compare_tables(x,y,chr,numeric_fields=metrics,atol=1e-10)
  results[[paste(chr,"raw")]] <- compare_tables(paste0(block,".tsv.gz"),paste0(original,".tsv.gz"),
        paste0(chr,"_sums"),numeric_fields=c(metrics,"gap_sum"),atol=1e-10,rtol=1e-12)
}
for (name in c("nearby_by_chr","nearby_support","nearby_splits","nearby_summary")) {
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(path,file))
  y <- read_tsv(file.path(ref,"results",file))
  key <- intersect(c("panel","chrom","window","pair","rule","role","group","metric"),names(x))
  exact <- c(key,"n","n_min","n_max","pairs","chromosomes","n_splits")
  tolerance <- switch(name,nearby_by_chr=1e-11,nearby_support=1e-12,1e-9)
  results[[name]] <- compare_tables(x,y,name,key,setdiff(names(x),exact),1e-10,tolerance)
  fields <- intersect(c("value","gap","hi","lo","chr_min","chr_max","omit_min","omit_max"),names(y))
  if (length(fields)) {
    status <- function(z) data.frame(z[key],sign(z[fields]))
    label <- paste0(name,"_sign")
    results[[label]] <- compare_tables(status(x),status(y),label,key)
  }
}
save_comparison(do.call(rbind,results),"verification/external/52bc.tsv")
