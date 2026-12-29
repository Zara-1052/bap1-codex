# Rscript verification/external/check_79hi.R
# For the independent residual projection and full-window sums use
# 1e-9, below the source's 2e-8 comparison and the 1e-8 design check.
# Printed inputs allow another 5.1e-11 relative at 11 significant digits.
source("verification/core/compare.R")
source("79_same_sites/laptop_data.R")
data.table::setDTthreads(1L)
folder <- "verification/external/iterations/79"
read_here <- function(name) read_tsv(file.path(local_tables,paste0(name,".tsv")))
tests <- list()
source <- read_here("local_sources")
orig <- read_npz(file.path(folder,"source.npz"))
terms <- c("T","M","H","EM","gap")
stopifnot(identical(dim(orig$separate),c(8L,4L,3L)))
reference <- source[terms]
for (k in 1:3) reference[[k]] <- as.vector(t(orig$separate[, ,k]))
reference$gap <- as.vector(t(orig$gaps))
reference$EM <- NA_real_
reference$EM[startsWith(source$stage,"adult")] <- as.vector(t(orig$assay))
tests$direct <- compare_tables(source[terms],reference,"unweighted sources",NULL,terms,1e-9)
observed <- read_here("local_sites")
primary <- read_tsv("58_evoc/tables/estimates.tsv.gz")
gap <- read_tsv("58_evoc/tables/rates.tsv.gz")
em <- read_tsv("57_em/tables/effects.tsv.gz")
for (i in seq_len(nrow(observed))) {
  label <- observed$effect[i]
  for (k in c("T","M","H")) {
    y <- subset(primary,group=="gain" & rule=="each1" & term=="A" & field==k & contrast==label)
    stopifnot(nrow(y)==1L,abs(y$value-observed[[k]][i])<1e-9)
  }
  go <- subset(gap,group=="gain" & rule=="all1" & method=="strong" & chemical=="T" & effect==label & side=="gap")
  stopifnot(nrow(go)==1L,abs(go$value-observed$gap[i])<1e-9)
}
e <- subset(em,group=="gain" & coverage=="each1" & response=="strand_T" & term=="A" & effect=="mut_minus_ctrl")
stopifnot(abs(e$value-observed$EM[observed$effect=="adult"])<1e-9)

# All 32 assigned comparisons times 20 omission rows. Include the
# retained window mass, number of measured sites and all 29 outcomes.
results <- readRDS(file.path(local_tables,"local_profiles.rds"))
support <- read_here("local_support")
raw <- do.call(rbind,lapply(seq_len(nrow(support)),function(i) {
  row <- support[i, ]
  key <- paste0(row$early,row$adult,row$sex)
  p <- results[[key]][[paste(row$mode,row$arm)]]
  data.frame(row,omit=0:19,p,row.names=NULL)
}))
target <- read_parquet(file.path(folder,"portable.parquet"))
ids <- c("mode","arm","early","adult","sex","omit")
tests$profiles <- compare_tables(raw,target,"portable",ids,setdiff(names(target),c(ids,"sites","windows")),1e-9)
estimates <- read_here("local_estimates")
match_key <- c("mode","arm","item")
local <- file.path("55_regulatory/tables","gain_quadratic_main_effects.tsv.gz")
archived <- file.path("../investigations/regulatory_dna/results","gain_quadratic_main_effects.tsv.gz")
for (version in c("R","historical")) {
  w <- read_tsv(if (version=="R") local else archived)
  s <- if (version=="R") read_here("transfer") else read_tsv("../reviews/audit_primary/transfer.tsv")
  w <- w[(w$mode=="core" & w$model=="calibrated") | (w$mode=="common" & w$model=="full"), ]
  w$arm <- c(case="KR",other="Ac",difference="KR_minus_Ac")[w$arm]
  w$item <- w$endpoint
  s <- s[s$label=="all", ]
  x <- rbind(w[c(match_key,"value","lo","hi")],s[c(match_key,"value","lo","hi")])
  key <- function(z) do.call(paste,z[match_key])
  idx <- match(key(estimates),key(x))
  stopifnot(length(idx)==174L,!anyNA(idx),!anyDuplicated(idx))
  numeric <- c("value","lo","hi")
  tol <- if (version=="R") 0 else 5.1e-11
  tests[[version]] <- compare_tables(estimates[names(x)],x[idx, ],version,match_key,numeric,1e-9,tol)
  pairs <- c("F2","M2","F1","M1")
  z <- estimates[!is.na(estimates$F2),c(match_key,pairs)]
  j <- match(key(z),key(s))
  stopifnot(nrow(z)==48,!anyNA(j),!anyDuplicated(j))
  tests[[paste(version,"pairs")]] <- compare_tables(z,s[j,names(z)],paste(version,"pairs"),match_key,pairs,1e-9,tol)
}
# BED and the text reassignment must also reproduce the results.
info <- read_here("bed_support")
core <- support[support$mode=="core", ]
core$column <- paste0("w",core$early,core$adult,core$sex)
core$full_change <- vapply(seq_len(nrow(core)),function(i) {
  r <- core[i, ]
  results[[substring(r$column,2)]][[paste("core",r$arm)]][1,"total_adult"]
},0.0)
tests$bed <- compare_tables(info,core[names(info)],"from BED",c("arm","column"),c("mass","full_change"),1e-10)
b <- read_here("bed_estimates")
names(b)[2] <- "item"
printed <- read_tsv("../verification/figure_data.tsv")
tests$labels <- compare_tables(b,printed[names(b)],"BED figure",c("arm","item"),c("value","lo","hi"),1e-9)
bed <- readRDS(file.path(local_tables,"bed_profiles.rds"))
for (arm in names(bed)) for (column in names(bed[[arm]])) {
  y <- bed[[arm]][[column]]
  expected <- results[[substring(column,2)]][[paste("core",arm)]][,colnames(y)]
  label <- paste(arm,column)
  tests[[label]] <- compare_tables(as.data.frame(y),as.data.frame(expected),label,NULL,colnames(y),1e-9)
}
save_comparison(do.call(rbind,tests),"verification/external/79hi.tsv")
