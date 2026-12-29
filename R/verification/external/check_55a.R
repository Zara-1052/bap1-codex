# Rscript verification/external/check_55a.R
# The independent ridge factorization uses centered terms and a direct
# Cholesky solve. Allow 1e-7 percentage points for correlated quadratic
# predictors. Verify both sets of bins exactly, including negative values.
source("verification/core/compare.R")
source("55_regulatory/normal_profiles.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
tables <- "55_regulatory/tables"
old <- "../investigations/regulatory_dna/results"
products <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/regulatory_dna")
evidence <- list()
grid <- regulatory_grid()
shared <- intersect(names(grid),names(readRDS("45_acquisition/tables/windows.rds")))
selected <- setdiff(shared,"ub_loss")
stopifnot(length(selected)==64,nrow(grid)==131550,ncol(grid)==190)
compact <- read_parquet("../investigations/acquisition/results/windows.parquet",selected)
evidence$grid <- compare_tables(grid[selected],compact,"shared",NULL,
                       selected[vapply(compact,is.double,TRUE)],1e-9)
ids <- read_tsv(file.path(old,"calibration_gain_quadratic.tsv"))
new <- read_tsv(file.path(tables,"calibration_gain_quadratic.tsv"))
evidence$ids <- compare_tables(new,ids[names(new)],"pools","name")
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
for (i in seq_len(nrow(ids))) {
  tag <- ids$name[i]
  path <- file.path(products,paste0(tag,".parquet"))
  stopifnot(digest::digest(file=path,algo="sha256")==ids$sha256[i],file.size(path)==ids$bytes[i])
  x <- readRDS(file.path(tables,paste0(tag,".rds")))
  y <- read_parquet(path)
  z <- pq$read_table(path,columns=list("__index_level_0__"),use_threads=FALSE)
  y$site <- as.numeric(reticulate::py_to_r(z$column(0L)$to_pylist()))
  stopifnot(!anyDuplicated(x$site),all(x$site==y$site))
  for (f in pred_levels) for (w in c(5,10)) {
    x[[paste(f,w)]] <- floor(x[[f]]/w)
    y[[paste(f,w)]] <- floor(y[[f]]/w)
  }
  evidence[[tag]] <- compare_tables(x,y,tag,"site",pred_levels,1e-7)
}
file <- "prediction_gain_quadratic.tsv"
y <- read_tsv(file.path(old,file))
evidence$diagnostics <- compare_tables(file.path(tables,file),y,"diagnostics",c("name","target","group"),
                                       names(y)[-(1:4)],1e-7)
save_comparison(do.call(rbind,evidence),"verification/external/55a.tsv")
