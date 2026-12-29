# Rscript verification/external/check_51mn.R
# Check all chromosome-specific summaries and per-locus products.
# Identical sequential double prefix sums warrant 1e-12 absolute
# per element. Use 1e-10 for weighted BLAS sums and derived ratios,
# plus one displayed unit at 13 and 10 significant digits.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
folder <- "51_dyads/distance"
tables <- "51_dyads/tables"
ref <- "../investigations/dyads"
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/dyads/radial")
sha <- function(file) digest::digest(file=file,algo="sha256")
a <- read_tsv(file.path(tables,"radial_inputs.tsv"))
b <- read_tsv(file.path(ref,"results/radial_inputs.tsv"))
stopifnot(all(b$source==sha(file.path(ref,"radial.py"))),all(a$source==sha("51_dyads/section_51m_distance_bands.R")))
checks <- list(manifest=compare_tables(a[1:3],b[1:3],"inputs"))
keys <- c("panel","band","lo","hi","mode","mask","fold")
for (i in seq_len(nrow(a))) {
  chr <- a$chrom[i]
  original <- file.path(packed,paste0(chr,".parquet"))
  x <- file.path(folder,paste0(chr,".rds"))
  y <- file.path(folder,paste0(chr,".tsv.gz"))
  exchange <- file.path(packed,paste0(chr,".tsv.gz"))
  stopifnot(sha(x)==a$hash[i],sha(y)==a$sums[i],sha(original)==b$hash[i],sha(exchange)==b$sums[i])
  candidate <- readRDS(x)
  source <- read_parquet(original)
  fields <- setdiff(names(source),c("chrom","panel","center","wide","core_n","flank_n"))
  checks[[chr]] <- compare_tables(candidate,source,chr,numeric_fields=fields,atol=1e-12)
  checks[[paste0(chr,"_sums")]] <- compare_tables(y,exchange,paste0(chr,"_sums"),c("chrom",keys),
     c("m0","h0","m1","h1","mm","mh","hm","hh"),atol=1e-10,rtol=1e-12)
}
for (name in c("distance_libraries","distance_summary")) {
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,"results",file))
  fields <- setdiff(names(x),c(keys,"n","n_sites","denom"))
  checks[[name]] <- compare_tables(x,y,name,keys,fields,atol=1e-10,rtol=1e-9)
  signs <- function(x) data.frame(x[keys],sign(x[fields]))
  tag <- paste0(name,"_sign")
  checks[[tag]] <- compare_tables(signs(x),signs(y),tag,keys)
}
save_comparison(do.call(rbind,checks),"verification/external/51mn.tsv")
