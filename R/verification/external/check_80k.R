# Rscript verification/external/check_80k.R
# Keep all counts and fifth memberships exact. Allow 2e-12
# absolute for ranks and 2e-11 plus 2e-14 relative for different
# summation orders including base-pair coverage in large windows.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
source("shared/retained_file.R")
old <- "../investigations/discordance/results"
out <- "80_discordance/tables"
checks <- list()
maps <- read_tsv(file.path(old,"maps.tsv.gz"))
d <- read_tsv(file.path(out,"maps.tsv.gz"))
checks$maps <- compare_tables(d,maps,"megabases",c("chrom","mb"),
       setdiff(names(d),c("chrom","mb","bins")),2e-11,2e-14)
checks$cor <- compare_tables(file.path(out,"map_rho.tsv"),file.path(old,"map_rho.tsv"),
       "map correlations",c("unit","predictor","outcome"),"rho",2e-12)
checks$fifth <- compare_tables(file.path(out,"map_fifths.tsv"),file.path(old,"map_fifths.tsv"),
       "fifths",c("predictor","fifth","field"),c("avg","median"),2e-11,2e-14)
checks$contact <- compare_tables(file.path(out,"contact_dna.tsv"),file.path(old,"contact_dna.tsv"),
       "contact bins",c("panel","field"),c("mean","genome_lo","genome_hi","median"),2e-11,2e-14)
# Compare membership directly against qcut on the original
# unrounded map values, including the two sparser map variants.
fields <- c("ub_map","ub_inter","ub_genic","me1_map")
reference <- read_parquet(local_object(file.path(old,"regional.parquet")),c("chrom","mb",fields))
key <- function(x) paste(x$chrom,x$mb)
j <- match(key(maps),key(reference))
stopifnot(!anyNA(j))
assigned <- read_tsv(file.path(out,"fifth_assignment.tsv"))
pd <- reticulate::import("pandas",convert=FALSE)
categories <- maps[c("chrom","mb")]
cuts <- list()
for (field in fields) {
  v <- reference[[field]][j]
  use <- is.finite(v)
  groups <- pd$qcut(v[use],5L,labels=FALSE,retbins=TRUE)
  score <- rep(NA_integer_,length(v))
  score[use] <- array_from_file(groups[[0L]])+1L
  categories[[field]] <- score
  boundary <- array_from_file(groups[[1L]])
  cuts[[field]] <- data.frame(predictor=field,boundary=0:5,cut=boundary,
                    ties=vapply(boundary,function(b) sum(v[use]==b),0L))
}
checks$membership <- compare_tables(assigned,categories,"qcut",c("chrom","mb"))
checks$cuts <- compare_tables(file.path(out,"map_cutoffs.tsv"),do.call(rbind,cuts),"qcut boundaries",
          c("predictor","boundary"),"cut",2e-14)
save_comparison(do.call(rbind,checks),"verification/external/80k.tsv")
