# 97_rna_discussion/section_97r10_equal_sample_counts.R
# Do adults have more RNA calls at five animals per genotype?
# Unit    Gene within one adjusted fit. Adult subsets overlap.
# Inputs  10a–d annotations and assigned fragments, 10f gene-level tests
#         from the retained and freshly quantified Salmon comparisons.
# Outputs 97_rna_discussion/tables/rna_{sets.rds,groups.tsv,genes.tsv.gz,
#         counts.tsv,summary.tsv,changes.tsv}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r10_equal_sample_counts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_rna_discussion/tables"
model_dirs <- c(retained="10_rna/tables",fresh="10_rna/requantified/models")
fit_dirs <- c(retained="10_rna/equal_samples/fits",fresh="10_rna/requantified/equal_samples/fits")
annotation <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
samples <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
threshold <- .05
minimum_fold <- 1.5
minimum_mean <- 50

# 1. The numbered suffix picks a control and mutant sharing age, sex,
# birth date and collection date. Preserve all 21 combinations of five
# such pairs. The spread describes sensitivity to which animals enter.
early <- subset(samples,stage=="p12")
adult <- subset(samples,stage=="adult")
adult$pair <- as.integer(sub("^.*([1-7])$","\\1",adult$public_name))
profiles <- unique(adult[c("pair","age_days","sex","birth_date","collection_date")])
stopifnot(nrow(profiles)==7L,all(table(adult$pair,adult$condition)==1L),all(table(early$condition)==5L))
choices <- combn(sort(profiles$pair),5L,simplify=FALSE)
groups <- lapply(choices,function(pair) adult[adult$pair %in% pair,])
names(groups) <- paste0("adult_",vapply(choices,paste,"",collapse=""))
groups <- c(list(early=early,adult=adult),groups)
members <- bind_rows(groups,.id="id")
print(table(members$id,members$condition))
write_precise(members,file.path(out,"rna_groups.tsv"))

# 2. The common gene family is fixed before reducing sample size.
# Include autosomal genes with at least 50 fragments per sample on
# average at each stage, pooling both genotypes within stage.
common_genes <- function(input) {
  counts <- read.delim(file.path(input,"salmon_all_estimated_gene_fragments.tsv"))
  i <- match(counts$gene_id,annotation$gene_id)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  mean_early <- rowMeans(counts[early$accession])
  mean_adult <- rowMeans(counts[adult$accession])
  chromosome <- annotation$chrom[i]
  eligible <- chromosome %in% paste0("chr",1:19) & mean_early>=minimum_mean & mean_adult>=minimum_mean
  data.frame(gene_id=counts$gene_id,chromosome,mean_early,mean_adult,eligible)
}
families <- lapply(model_dirs,common_genes)
print(table(families$retained$eligible,families$fresh$eligible))
write_precise(bind_rows(families,.id="route"),file.path(out,"rna_genes.tsv.gz"))

# 3. Look at one adjusted test against zero and the separate test
# against an absolute effect larger than log2(1.5). An estimate passing
# the fold cutoff can have a confidence interval crossing that cutoff.
example <- read.delim(file.path(fit_dirs["retained"],"early_adjusted.tsv.gz"))
different <- subset(example,q<threshold & abs(logFC)>log2(minimum_fold) &
                     (is.na(bounded_q) | bounded_q>=threshold))
print(head(different))

# 4. Reapply BH to all fixed-family positions, using p=1 for any
# missing test. The ordinary family keeps DESeq2's independent filter.
# The bounded test must be regenerated in 10f if minimum_fold changes.
count_results <- function(tests,scope,common) {
  if (scope=="common") {
    i <- match(common,tests$gene_id)
    tests <- tests[i,]
    tests$gene_id <- common
    tests$p[is.na(tests$p)] <- 1
    tests$bounded_p[is.na(tests$bounded_p)] <- 1
    tests$q <- p.adjust(tests$p,"BH")
    tests$bounded_q <- p.adjust(tests$bounded_p,"BH")
  }
  rules <- list(q_only=tests$q<threshold,
      q_and_1.5_fold=tests$q<threshold & abs(tests$logFC)>log2(minimum_fold),
      test_1.5_fold=tests$bounded_q<threshold)
  selected <- lapply(rules,function(use) tests$gene_id[which(use)])
  totals <- bind_rows(lapply(names(rules),function(criterion) {
    x <- tests$logFC[which(rules[[criterion]])]
    stopifnot(all(is.finite(x)))
    data.frame(scope,criterion,denominator=nrow(tests),valid_q=sum(is.finite(tests$q)),
               n=length(x),up=sum(x>0),down=sum(x<0))
  }))
  list(selected=selected,totals=totals)
}
sets <- tallies <- list()
for (route in names(fit_dirs)) {
  family <- families[[route]]
  common <- family$gene_id[family$eligible]
  for (id in names(groups)) {
    file <- file.path(fit_dirs[[route]],paste0(id,"_adjusted.tsv.gz"))
    tests <- read.delim(file)
    stopifnot(!anyDuplicated(tests$gene_id))
    for (scope in c("standard","common")) {
      counted <- count_results(tests,scope,common)
      k <- paste(route,id,scope)
      sets[[k]] <- counted$selected
      tallies[[k]] <- data.frame(route,id,per_group=nrow(groups[[id]])/2,counted$totals)
    }
  }
}
counts <- bind_rows(tallies)
by_criterion <- counts %>% group_by(route,scope,criterion) %>%
  summarise(early=n[id=="early"],adult=n[id=="adult"],
            minimum=min(n[startsWith(id,"adult_")]),median=median(n[startsWith(id,"adult_")]),
            maximum=max(n[startsWith(id,"adult_")]),
            higher=sum(n[startsWith(id,"adult_")]>early),
            same=sum(n[startsWith(id,"adult_")]==early),
            lower=sum(n[startsWith(id,"adult_")]<early),.groups="drop")
print(as.data.frame(by_criterion))
stopifnot(all(by_criterion$higher+by_criterion$same+by_criterion$lower==length(choices)))

# 5. Compare the identities of the genes behind equal counts. Rerunning
# Salmon on the same reads adds no independent biological replication.
changes <- list()
for (id in names(groups)) for (scope in c("standard","common")) {
  old <- sets[[paste("retained",id,scope)]]
  fresh <- sets[[paste("fresh",id,scope)]]
  for (criterion in names(old)) {
    a <- old[[criterion]]
    b <- fresh[[criterion]]
    changes[[length(changes)+1L]] <- data.frame(id,scope,criterion,retained=length(a),fresh=length(b),
            entering=length(setdiff(b,a)),leaving=length(setdiff(a,b)))
  }
}
saveRDS(sets,file.path(out,"rna_sets.rds"))
write_precise(counts,file.path(out,"rna_counts.tsv"))
write_precise(by_criterion,file.path(out,"rna_summary.tsv"))
write_precise(bind_rows(changes),file.path(out,"rna_changes.tsv"))
cat("Saved",nrow(counts),"adjusted discovery counts in",out,"\n")
