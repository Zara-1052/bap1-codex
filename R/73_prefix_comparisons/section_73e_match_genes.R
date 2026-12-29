# 73_prefix_comparisons/section_73e_match_genes.R
# Can we reduce the remaining differences between the two Bap1 tails?
# Unit: a pair of expressed long genes matched without replacement.
# Inputs: 73d eligible genes, 72d training fold.
# Outputs: 73_prefix_comparisons/tables/{raw_gene_pairs,raw_gene_balance,
# pair_distances,paired_means}.tsv and {gene_pairs,assignment}.rds
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73e_match_genes.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/transfer_groups.R")
source("73_prefix_comparisons/optimal_pairs.R")
source("shared/precision.R")
panel <- transfer_panel()
training <- gene_states()$test_0
n_pairs <- 100L

# 1. The 73d expression and length strata left unequal mean lengths
# and different methylation baselines. Bring the two groups closer
# in log length, log measured dyad density, log RNA and normal
# developmental state. Both lab genotypes enter the state averages.
features <- matching_features(panel,training)
reference_sd <- vapply(features,sd,0.0)
strong <- which(panel$tail=="strong_loss")
weak <- which(panel$tail=="weak_loss")
print(head(data.frame(name=panel$name[strong],features[strong, ]),3))

# 2. Minimize the total squared standardized distance subject to
# exactly 100 pairs. Each tail can contribute at most one instance
# of any gene. The remaining genes are available for the broad test.
fit <- match_gene_tails(features,strong,weak,n_pairs)
pairs <- fit$pairs
distance <- data.frame(pair=pairs$pair,strong=panel$id[pairs$strong],
                  weak=panel$id[pairs$weak],squared_distance=pairs$cost)
cat("Total squared distance",fit$objective,"lower bound",fit$lower_bound,"\n")
print(head(distance))
print(data.frame(panel[c(pairs$strong[1],pairs$weak[1]),c("id","name","tail")],
                 features[c(pairs$strong[1],pairs$weak[1]), ]))
write_precise(distance,file.path(transfer_tables,"pair_distances.tsv"))
saveRDS(list(strong=panel$id[strong],weak=panel$id[weak],fit=fit),
                  file.path(transfer_tables,"assignment.rds"))

# 3. Keep both members of every pair in the exact row order of the
# strong tail. Their training and held-out changes remain distinct.
i <- as.vector(rbind(pairs$strong,pairs$weak))
selected <- data.frame(pair=rep(pairs$pair,each=2L),
             panel[i,c("id","tail","name","chrom","start","end")],features[i, ],
             panel[i,c("train","test","train_pc","test_pc")],row.names=NULL)
stopifnot(!anyDuplicated(selected$id),all(table(selected$pair,selected$tail)==1L))
write_precise(selected,file.path(transfer_tables,"raw_gene_pairs.tsv"))
saveRDS(selected,file.path(transfer_tables,"gene_pairs.rds"))

# 4. Express the difference in means in standard deviations across
# *all* eligible genes. Matching can reduce, but need not eliminate,
# differences. This selection is exploratory and uses the same PC
# libraries twice even though their measurement sites are disjoint.
difference <- function(a,b) (colMeans(features[a, ])-colMeans(features[b, ]))/reference_sd
balance <- data.frame(variable=names(features),before=difference(strong,weak),
                      after=difference(pairs$strong,pairs$weak),reference_sd,row.names=NULL)
print(balance)
means <- selected %>% group_by(tail) %>% summarise(across(where(is.numeric),mean),.groups="drop")
print(as.data.frame(means))
write_precise(balance,file.path(transfer_tables,"raw_gene_balance.tsv"))
write_precise(means,file.path(transfer_tables,"paired_means.tsv"))
cat(nrow(selected),"genes in",n_pairs,"pairs in",transfer_tables,"\n")
