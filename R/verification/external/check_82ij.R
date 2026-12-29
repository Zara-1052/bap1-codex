# Rscript verification/external/check_82ij.R
# Check every pairing, jointly present call, library and assignment.
# Averaged weight sums tolerate 1e-15. Ratios, weighted means and QR
# coefficients allow 1e-10 plus 2e-13 relative on larger weighted counts.
# The nine-significant-digit ratio export adds 5.01e-9 relative.
source("verification/core/compare.R")
source("82_spatial_matches/matched_weights.R")
suppressPackageStartupMessages(library(Matrix))
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/82/controls"
data.table::setDTthreads(1L)
average <- readRDS(file.path(match_tables,"average_weights.rds"))
source <- read_npz(file.path(replay,"average.npz"))
keys <- read_tsv(file.path(replay,"average_keys.tsv"))
stopifnot(all(average$row==source$row),identical(dim(average$weight),dim(source$mass)))
gap <- abs(as.matrix(average$weight)-source$mass)
stopifnot(all((as.matrix(average$weight)>0)==(source$mass>0)),max(gap)<1e-15)
weights <- data.frame(keys,n=ncol(gap),different=rowSums(gap!=0),max_abs=apply(gap,1,max))
write_precise(weights,"verification/external/82i_weights.tsv")
tests <- list(keys=compare_tables(average$labels,keys,"averaged labels"))
read_text <- function(folder,name) {
  file <- file.path(folder,paste0(name,if (name=="pilot_interactions") ".tsv" else ".tsv.gz"))
  if (startsWith(name,"pilot")) return(data.table::fread(file,data.table=FALSE,colClasses=c(pair="character")))
  read_tsv(file)
}
for (name in c("pilot","pilot_interactions","mark_by_library","mark_ratios")) {
  binary <- name=="mark_by_library"
  x <- if (binary) readRDS(file.path(match_tables,paste0(name,".rds"))) else read_text(match_tables,name)
  target <- read_parquet(file.path(replay,paste0(name,".parquet")))
  key <- c(model_keys,"group")
  if (startsWith(name,"pilot")) {
    key <- c(if (name=="pilot") key,"context","pair","method","zone","estimator")
  } else key <- c(key,"anchor","reference","mark","scale",if (!binary) "selection")
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(target[key]))
  approx <- setdiff(names(x),c(key,"total","extreme","n_ctrl","n_mut"))
  tests[[name]] <- compare_tables(x,target,name,key,approx,1e-10,2e-13)
  if (!binary) {
    tol <- if (name=="mark_ratios") 5.01e-9 else 2e-13
    tests[[paste(name,"printed")]] <- compare_tables(x,read_text(old,name),
                                      paste(name,"printed"),key,approx,1e-10,tol)
  } else {
    tests$original <- compare_tables(x,read_parquet(file.path(old,"mark_by_library.parquet")),
                                     "original library",key,approx,1e-10,2e-13)
  }
  i <- match(do.call(paste,x[key]),do.call(paste,target[key]))
  relevant <- intersect(c("diff","deep_diff","adjusted","adjusted_lo","adjusted_hi",
                         "interaction","deep_interaction"),approx)
  for (field in relevant) stopifnot(all(sign(x[[field]])==sign(target[[field]][i]),na.rm=TRUE))
}
save_comparison(do.call(rbind,tests),"verification/external/82ij.tsv")
