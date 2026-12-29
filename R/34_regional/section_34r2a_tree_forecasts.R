# 34_regional/section_34r2a_tree_forecasts.R
# Could a nonlinear model account for more DNA variation without PC1?
# Unit  one 25 kb bin held out together with a fixed group of chromosomes
# Inputs  34r1 design and its 34f, 34p1 and 34q2 inputs
# Outputs  34_regional/tables/tree/{population}_{outcome}_{model}_fold*.rds
# Working directory  research/R. Rscript 34_regional/section_34r2a_tree_forecasts.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
out <- "34_regional/tables"
folder <- file.path(out,"tree")
dir.create(folder,showWarnings = FALSE)
d <- rna_inputs(out)
design <- readRDS(file.path(out,"rna_adjust_design.rds"))
groups <- c("all","no_ATAC")
requested <- Sys.getenv("RNA_TREE_GROUP","both")
if (requested != "both") groups <- match.arg(requested,groups)
completed <- as.integer(Sys.getenv("RNA_TREE_VERIFIED_PREFIX","0"))
stopifnot(completed %in% 0:69, completed == 0L || length(groups) == 1L)
tree <- reticulate::import("sklearn.ensemble",convert = FALSE)$HistGradientBoostingRegressor
np <- reticulate::import("numpy",convert = FALSE)

# 34r2a.1  Direct comparison to the ridge model with the same inputs -------
# Use the original estimator and settings. A whole chromosome always
# belongs to one fold. A library is shared across folds. Prediction
# accuracy therefore describes new regions in these biological samples.
predict_group <- function(x, y, block, held) {
    test <- block == held
    train <- !test
    stopifnot(all(is.finite(x)), all(is.finite(y)), any(test), any(train))
    estimator <- tree(max_iter = 120L, learning_rate = .075, l2_regularization = 1,
                      max_leaf_nodes = 20L, min_samples_leaf = 120L,
                      early_stopping = FALSE, random_state = 1171L)
    estimator$fit(np$ascontiguousarray(x[train, ,drop = FALSE]),np$array(y[train]))
    array_from_file(estimator$predict(np$ascontiguousarray(x[test, ,drop = FALSE])))
}

# 34r2a.2  Compare the classified sum and 5hmCG share ---------------------
# The first model uses chromatin and sequence without PC1 or RNA.
# Inspect its predictors before extending the comparison. The no_ATAC
# group changes the sites entering the DNA response only.
print(design$models$base)
for (population in groups) {
    x <- d[design$eligible[[population]]]
    block <- as.integer(sub("^chr","",x$chrom)) %% 5L
    print(table(block))
    targets <- rna_targets(population)
    index <- 0L
    for (outcome in c("fraction","total")) {
        y <- x[[targets[[outcome]]]]
        for (model in tree_sets) {
            fields <- design$models[[model]]
            predictors <- as.matrix(x[, ..fields])
            for (held in 0:4) {
                index <- index + 1L
                if (index <= completed) next
                predicted <- predict_group(predictors,y,block,held)
                test <- block == held
                stopifnot(length(predicted) == sum(test),all(is.finite(predicted)))
                estimates <- data.table(x[test, .(chrom,start,end)], observed = y[test], predicted)
                id <- paste(population,outcome,model,paste0("fold",held),sep = "_")
                saveRDS(estimates,file.path(folder,paste0(id,".rds")))
                cat(index,"of 70",id,nrow(estimates),"held-out values\n")
            }
        }
    }
}
cat("Saved nonlinear test predictions in",folder,"\n")
