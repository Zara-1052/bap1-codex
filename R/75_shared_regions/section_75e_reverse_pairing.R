# 75_shared_regions/section_75e_reverse_pairing.R
# Does the stronger Bap1 response predict the same raw TKO shift after reversing folds?
# Unit: an eligible long gene in either a 172-gene tail or a 100-gene matched subset.
# Inputs: 73d–e gene roster and assignment, 72d training folds, 75b shared profiles.
# Outputs: 75_shared_regions/tables/{alternate_pairs,alternate_genes}.tsv,
# transfer_members.tsv.gz and reverse_assignment.rds
# Working directory: research/R
# Rscript 75_shared_regions/section_75e_reverse_pairing.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/region_changes.R")
source("73_prefix_comparisons/optimal_pairs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
panel <- transfer_panel()
halves <- gene_states()[c("test_0","test_1")]
data <- shared_profiles("r1_or_r2")
draws <- rbind(observed=rep(1,19L),pc_draws())
number <- 100L

# 1. Keep length and expression groups unchanged. Reverse only
# the Bap1 fold used for ranks and the DNA features used for pairing.
# This sensitivity orders the same twelve features by mark.
choose_pairs <- function(fold) {
  training <- halves[[fold+1L]]
  holdout <- halves[[2L-fold]]
  p <- gene_tails(panel,training,holdout)
  design <- matching_features(p,training)
  design <- design[c("log_length","log_density","log_pc","log_gc",
                     "p7_m","wt_m","a_m","e_m","p7_h","wt_h","a_h","e_h")]
  strong <- which(p$tail=="strong_loss")
  weak <- which(p$tail=="weak_loss")
  match <- match_gene_tails(design,strong,weak,number)
  pairs <- match$pairs
  ids <- data.frame(fold,i=p$id[pairs$strong],j=p$id[pairs$weak])
  p$paired <- p$id %in% c(ids$i,ids$j)
  p$fold <- fold
  list(genes=p,ids=ids,fit=match)
}
first <- choose_pairs(0L)
reverse <- choose_pairs(1L)
previous <- transfer_pairs()
stopifnot(identical(first$ids$i,previous$id[previous$tail=="strong_loss"]),
          identical(first$ids$j,previous$id[previous$tail=="weak_loss"]))
cat("Recurring pairs by member. Strong",length(intersect(first$ids$i,reverse$ids$i)),
    "weak",length(intersect(first$ids$j,reverse$ids$j)),"\n")
members <- bind_rows(first$genes,reverse$genes)
print(filter(members,name %in% c("Col19a1","Fndc3a")) %>% select(name,fold,train,test,tail,paired))
write_precise(members,file.path(common_tables,"transfer_members.tsv.gz"))
write_precise(bind_rows(first$ids,reverse$ids),file.path(common_tables,"alternate_pairs.tsv"))
saveRDS(list(first=first$fit,reverse=reverse$fit),file.path(common_tables,"reverse_assignment.rds"))

# 2. Require measured raw differences on the entire eligible roster
# before selecting tails. A group is a set of genes and chromosomes
# are the resampling units. The two genes in a pair need not be nearby.
subset_genes <- data %>% filter(window=="gene",id %in% panel$id) %>%
       mutate(comparison=paste(control,support,sep="_"))
responses <- list()
for (tag in unique(subset_genes$comparison)) {
  gene <- subset_genes[subset_genes$comparison==tag, ]
  missing <- anti_join(panel,gene,by="id")
  if (nrow(missing)) {print(head(missing));stop("Incomplete signal in ",tag)}
  stopifnot(!anyDuplicated(gene$id))
  gene <- gene[match(panel$id,gene$id), ]
  responses[[tag]] <- data.frame(m=gene$obsTK_m-gene$obsWT_m,
      h=gene$obsTK_h-gene$obsWT_h,s=gene$obsTK_s-gene$obsWT_s)
}

# 3. Use the same chromosome draws for the strong and weak tails.
# The PC values use the same complete libraries in both fold tests.
# Only the lab training and validation sites and pools are disjoint.
tail_effects <- function(p,signal,group) {
  keep <- if (group=="pairs") p$paired else rep(TRUE,nrow(p))
  strong <- keep & p$tail=="strong_loss"
  weak <- keep & p$tail=="weak_loss"
  values <- as.matrix(data.frame(p[c("train","test")],signal))
  stopifnot(sum(strong)==sum(weak),!anyNA(values))
  average <- function(rows) chromosome_means(values[rows, ],p$chrom[rows],draws)
  delta <- average(strong)-average(weak)
  limits <- chromosome_limits(delta[-1, ])
  data.frame(group,n_tail=sum(strong),term=colnames(values),
    strong=colMeans(values[strong, ]),weak=colMeans(values[weak, ]),
    difference=delta[1, ],lo=limits[,1],hi=limits[,2],row.names=NULL)
}
results <- list()
for (p in list(first$genes,reverse$genes)) {
  fold <- p$fold[1]
  for (tag in names(responses)) for (group in c("tails","pairs")) {
    results[[paste(fold,tag,group)]] <- data.frame(fold,control=tag,tail_effects(p,responses[[tag]],group))
  }
}
effects <- bind_rows(results)
print(filter(effects,group=="pairs",term=="h"))
print(filter(effects,group=="pairs",control=="both_matched6",term %in% c("train","test")))
write_precise(effects,file.path(common_tables,"alternate_genes.tsv"))
cat(nrow(effects),"training-fold comparisons under",common_tables,"\n")
