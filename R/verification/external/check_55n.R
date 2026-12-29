# Rscript verification/external/check_55n.R
# Every archived group estimate and pool symbol. Use the historical
# eleven-digit precision for table values. Compare labels and types
# exactly, including the signs and retained counts in the scatter.
source("verification/core/compare.R")
tables <- "55_regulatory/tables"
prior <- "../investigations/regulatory_dna/results"
key <- c("mode","contrast","model","arm","endpoint")
x <- read_tsv(file.path(tables,"figure_groups.tsv"))
y <- read_tsv(file.path(prior,"figure_groups.tsv"))
ev <- list(groups=compare_tables(x,y,"estimates",key,setdiff(names(y),key),1e-9,5.1e-10))
plots <- readRDS(file.path(tables,"plot_data.rds"))
for (name in c("trajectory_points","chemical_points")) {
  z <- plots[[name]]
  j <- match(paste(z$arm,z$endpoint),paste(y$arm,y$endpoint))
  values <- as.matrix(y[c("M1","M2","F1","F2")])
  expected <- values[cbind(j,match(z$pool,colnames(values)))]
  stopifnot(all(z$sex==substr(z$pool,1,1)),all(is.finite(expected)))
  ev[[name]] <- compare_tables(data.frame(observed=z$measured),data.frame(observed=expected),name,NULL,
                              "observed",1e-9,5.1e-10)
}
prior_pairs <- subset(read_tsv(file.path(prior,"figure_individual_pairs.tsv.gz")),screen==11)
prior_pairs$direction <- with(prior_pairs,ifelse(rate_both_expected_0_joint,"Both predicted signs",
                             ifelse(rate_both_reverse_0_joint,"Both reversed","Other")))
p <- c("KR","Ac","KR_average","Ac_average","direction")
ev$points <- compare_tables(plots$points[p],prior_pairs[p],"classification",p[1:2],p[3:4],1e-10,5.1e-9)
fields <- c("model","value","lo","hi","min_ess")
models <- c("covered","calibrated","normal","control","ub","active","full")
stopifnot(identical(plots$forest$model,models))
ev$forest <- compare_tables(plots$forest[fields],subset(y,mode=="common" & model %in% models)[fields],
             "adjustments","model",fields[-1],1e-9,5.1e-10)
save_comparison(do.call(rbind,ev),"verification/external/55n.tsv")
