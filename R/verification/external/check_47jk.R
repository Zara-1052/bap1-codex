# Rscript verification/external/check_47jk.R
# One last printed digit for 8-digit fitted values and 9-digit release
# effects. Test directions, point cutoffs, p/q decisions and all identities
# separately. Compare the unrounded coefficients to a real source rerun.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
src <- reticulate::import_from_path("reversals",path=normalizePath("../investigations/progression"),convert=FALSE)
est <- reticulate::py_to_r(src$estimates())
fit <- readRDS(file.path(tables,"gene_conjunctions.rds"))
checks <- list()
effects <- c("P12_mc","P12_hmc","adult_mc","adult_hmc")
checks$fit <- compare_tables(fit[names(est)],est,"unrounded",
  numeric_fields=c(effects,paste0(effects,"_se")),atol=1e-12)
for (threshold in c(0,.5,1,2)) {
  tag <- paste0("aligned_",threshold)
  call <- function(x) {
    a <- as.matrix(x[effects])
    as.data.frame(sign(a)*(abs(a)>threshold))
  }
  checks[[tag]] <- compare_tables(call(fit),call(est),tag)
}
for (name in c("release_comparison.tsv.gz","cross_age_directions.tsv.gz",
               "gene_conjunctions.tsv.gz","gene_conjunction_counts.tsv")) {
  x <- read_tsv(file.path(tables,name))
  y <- read_tsv(file.path(ref,name))
  continuous <- switch(name,"release_comparison.tsv.gz"=grep("_(q|delta|common|coverage)$",names(x),value=TRUE),
    "gene_conjunctions.tsv.gz"=c(effects,grep("_(se|p|q)$",names(x),value=TRUE)),
    "gene_conjunction_counts.tsv"=c("smallest","minimum_q"),character())
  interval <- if (startsWith(name,"gene_conjunctions.")) 1e-7 else 1e-8
  checks[[name]] <- compare_tables(x,y,name,numeric_fields=continuous,atol=1e-13,rtol=interval)
  if (name=="gene_conjunctions.tsv.gz") {
    p <- grep("_(p|q)$",names(x),value=TRUE)
    for (cut in c(.05,.1)) {
      label <- paste0("probability_",cut)
      checks[[label]] <- compare_tables(as.data.frame(x[p]<cut),as.data.frame(y[p]<cut),label)
    }
  }
}
save_comparison(do.call(rbind,checks),"verification/external/47jk.tsv")
