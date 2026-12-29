# Rscript verification/external/check_47f.R
# Shared products of 16 pool percentages are differenced after summation.
# The source checks the direct version at 1e-8 absolute and relative.
# Require the same here plus identical positive signs and exclusions of 0.
source("verification/core/compare.R")
source("shared/formats.R")
verification <- "verification/external"
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
src <- reticulate::import_from_path("geometry",path=normalizePath("../investigations/progression"),convert=FALSE)
assignments <- read_tsv(file.path(tables,"assignments.tsv"))
weights <- array_from_file(src$CUT)
for (k in 1:16) for (b in 1:2) {
  ids <- which(colSums(abs(weights[k,b,,]))>0)
  stopifnot(identical(ids,which(assignments$half[assignments$split==k-1]==b)))
}
keys <- list(projection=c("panel","metric","centered","method","predictor","response","n"),
             pooled_scores=c("panel","metric","split","adult_batch","centered","library","stage","condition"))
keys$omissions <- c(keys$projection,"drop")
checks <- list()
for (name in names(keys)) {
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  id <- keys[[name]]
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  checks[[name]] <- compare_tables(x,y,name,id,setdiff(names(y),id),atol=1e-8,rtol=1e-8)
  if (name=="projection") {
    decisions <- function(z) data.frame(z[id],positive=z$slope>0,above=z$slope_lo>0,
         below=z$slope_hi<0,offset_positive=z$offset_lo>0,offset_negative=z$offset_hi<0,
         supported=z$fraction_lo>0,over_one=z$fraction>1)
    checks$threshold <- compare_tables(decisions(x),decisions(y),"decisions",id)
  }
}
save_comparison(do.call(rbind,checks),file.path(verification,"47f.tsv"))
