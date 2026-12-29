# Rscript verification/external/check_51c.R
# Identical split matrices and directions. Allow 1e-8 absolute
# for cancellation of pooled squared percentage terms (up to 10^4)
# and one final step in a ten-digit export. No interpolation of
# missing values when disjoint power is nonpositive.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "51_dyads/tables"
ref <- "../investigations/dyads/results"
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
src <- reticulate::import_from_path("contrasts",path=normalizePath("../investigations/dyads"),convert=FALSE)
weights <- readRDS(file.path(tables,"split_weights.rds"))
set <- reticulate::py_to_r(src$CONTRAST)
stopifnot(identical(names(set),names(weights)))
for (key in names(set)) stopifnot(all(set[[key]]==weights[[key]]))
cat(length(set),"split matrices verified\n")
checks <- list()
for (term in c("products","libraries","omissions")) {
  file <- paste0("fractions_",term,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  key <- intersect(c("panel","window","series","component","split","library","omitted"),names(x))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  numeric <- grep("^(mc|hmc|M2|H2|MH|S2|cosine)",names(y),value=TRUE)
  checks[[term]] <- compare_tables(x,y,term,key,numeric,atol=1e-8,rtol=1e-9)
  signs <- function(z) data.frame(z[key],sign(z[numeric]))
  checks[[paste(term,"directions")]] <- compare_tables(signs(x),signs(y),paste0(term,"_signs"),key)
}
save_comparison(do.call(rbind,checks),"verification/external/51c.tsv")
