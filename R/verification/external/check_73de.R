# Rscript verification/external/check_73de.R
# Exact IDs, eligibility, bin sizes, ranks, ties, tail and optimal pairs.
# 2e-11 in standardized values, changes and distances permits decimal
# expression import and reductions in twelve standardized dimensions.
# 2e-14 relative tolerance also covers highly expressed genes.
source("verification/core/compare.R")
source("73_prefix_comparisons/transfer_groups.R")
data.table::setDTthreads(1L)
original <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/73"
results <- list()
ranks <- read_parquet(file.path(replay,"tail_ranks.parquet"))
panel <- transfer_panel()
results$ranks <- compare_tables(panel[names(ranks)],ranks,"gene ranks",NULL)
results$bounds <- compare_tables(file.path(transfer_tables,"cut_points.tsv"),
               read_parquet(file.path(replay,"boundaries.parquet")),"cut points",c("variable","edge"),
               "boundary",2e-11,2e-14)
values <- c("gc56","pc56","train","test","train_pc","test_pc","gc_base","pc_base")
results$panel <- compare_tables(file.path(transfer_tables,"transfer_genes.tsv.gz"),
               file.path(original,"transfer_genes.tsv.gz"),"tails in order",NULL,values,2e-11,2e-14)
fit <- readRDS(file.path(transfer_tables,"assignment.rds"))
selected <- c(fit$strong,fit$weak)
design <- data.frame(fit$fit$z[match(selected,panel$id), ],id=selected)
results$design <- compare_tables(design,read_parquet(file.path(replay,"z.parquet")),
                "standardized features",NULL,colnames(fit$fit$z),2e-11)
costs <- function(x) data.frame(strong=rep(fit$strong,length(fit$weak)),
                   weak=rep(fit$weak,each=length(fit$strong)),distance=as.vector(x))
results$cost <- compare_tables(costs(fit$fit$cost),costs(read_npy(file.path(replay,"distances.npy"))),
          "every possible pair",c("strong","weak"),"distance",2e-11)
results$pairs <- compare_tables(transfer_pairs(),file.path(original,"raw_gene_pairs.tsv"),
          "matched pairs in order",NULL,c(colnames(fit$fit$z),"train","test","train_pc","test_pc"),2e-11)
results$balance <- compare_tables(file.path(transfer_tables,"raw_gene_balance.tsv"),
         file.path(original,"raw_gene_balance.tsv"),"balance","variable",c("before","after","reference_sd"),2e-11)
save_comparison(do.call(rbind,results),"verification/external/73de.tsv")
