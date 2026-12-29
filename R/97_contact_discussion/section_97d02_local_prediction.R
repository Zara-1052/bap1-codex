# 97_contact_discussion/section_97d02_local_prediction.R
# Which local signal improves predictions inside a gene?
# HTML 18. Unit is an external-reference gene or one of its 5 kb bins.
# Inputs are 97d01 gene support, 38e RNA counts, 34b scaling, 38f1 DNA
# changes and the held-out predictions from 38t2.
# Outputs in 97_contact_discussion/tables are RNA_positions.tsv.gz,
# RNA_libraries.tsv and prediction_gain.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d02_local_prediction.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "97_contact_discussion/tables"
genes <- "38_gene_contacts/tables"
support <- data.table::fread(file.path(tables,"gene_support.tsv.gz"),data.table=FALSE)
libraries <- read.delim("34_regional/tables/rna_bin_libraries.tsv")
counts <- as.data.frame(readRDS(file.path(genes,"rna_5kb.rds")))
dna <- as.data.frame(readRDS(file.path(genes,"scale_input.rds")))
prediction_folder <- file.path(genes,"synthesis")
same_gene <- readRDS(file.path(prediction_folder,"transfer_within.rds"))
gene_means <- readRDS(file.path(prediction_folder,"transfer_between.rds"))
outcomes <- c("F1","F2","T1","T2")
tests <- c("lab_RNA","lab_ac","external_ac","granule","external")
example_gene <- "Kirrel3"
keys <- c("chrom","start","gene")

# 1. The local RNA predictor uses seven controls out of 14 libraries
# recounted on the 5 kb grid. Divide each count by the effective size
# from 34b and average CPM before taking the base-two log.
stopifnot(identical(libraries$sample,setdiff(names(counts),keys)),!anyDuplicated(counts[keys]))
libraries$control <- grepl("Ctrl",libraries$sample)
raw <- as.matrix(counts[libraries$sample])
libraries$assigned_here <- colSums(raw)
cpm <- sweep(raw*1e6,2,libraries$effective,"/")
rna <- counts[keys] %>%
  mutate(control_count=rowSums(raw[,libraries$control]),RNA=log2(.1+rowMeans(cpm[,libraries$control])))
print(libraries[c("sample","control","assigned_here","effective")])
cat(sum(rna$control_count==0),"bins with zero control fragments\n")
write_precise(libraries,file.path(tables,"RNA_libraries.tsv"))

# 2. Restrict to genes with at least six represented bins and the external
# reference. Between genes compare their means. Within genes subtract
# each gene's own mean. The same restriction applies to all predictors.
used <- support %>% filter(prediction) %>% select(gene,gene_id,name,positions)
paired <- dna %>% select(all_of(keys),all_of(outcomes),ac10,ac14,ac20) %>%
  left_join(rna,by=keys,relationship="one-to-one") %>%
  left_join(used,by="gene",relationship="many-to-one")
if(anyNA(paired)) {
  print(head(paired[!complete.cases(paired), ]))
  stop("A DNA bin lacks RNA, a gene label or a reference value")
}
grouped <- paired %>% group_by(gene)
means <- grouped %>%
  summarise(across(all_of(c(outcomes,"RNA")),mean),positions=n(),.groups="drop")
deviations <- grouped %>%
  mutate(across(all_of(c(outcomes,"RNA")),~.x-mean(.x),.names="within_{.col}")) %>% ungroup()
print(deviations %>% filter(name==example_gene) %>%
        select(start,control_count,RNA,within_RNA,ac20,T1,within_T1) %>% head())
write_precise(deviations,file.path(tables,"RNA_positions.tsv.gz"))

# 3. The predictor for batch 1 was learned from batch 2 on 18 other
# chromosomes, then the assignment was reversed. Section 38t2 fits the
# coefficients. Join on explicit coordinates to protect against row order.
within <- left_join(deviations,as.data.frame(same_gene),by=keys,relationship="one-to-one")
between <- left_join(means,as.data.frame(gene_means),by="gene",relationship="one-to-one")
stopifnot(nrow(within)==nrow(same_gene),nrow(between)==nrow(gene_means))
score <- function(x,level,outcome,test) {
  local <- level=="within"
  weight <- if (local) 1/x$positions else rep(1,nrow(x))
  y <- x[[if (local) paste0("within_",outcome) else outcome]]
  baseline <- x[[paste0("P12_",outcome)]]
  extended <- x[[paste0(test,"_",outcome)]]
  total <- sum(weight*(y-weighted.mean(y,weight))^2)
  before <- sum(weight*(y-baseline)^2)
  after <- sum(weight*(y-extended)^2)
  stopifnot(all(is.finite(c(total,before,after))),total>0)
  data.frame(level,outcome,test,units=nrow(x),genes=n_distinct(x$gene),
             denominator=total,baseline_sse=before,expanded_sse=after,
             gain=(before-after)/total,percentage_points=100*(before-after)/total)
}
print(score(within,"within","T1","external_ac"))
estimates <- list()
for(outcome in outcomes) for(test in tests) {
  estimates[[length(estimates)+1]] <- score(within,"within",outcome,test)
  estimates[[length(estimates)+1]] <- score(between,"between",outcome,test)
}
gains <- bind_rows(estimates)
print(gains %>% filter(level=="within",startsWith(outcome,"T")) %>%
        select(test,outcome,genes,percentage_points))
write_precise(gains,file.path(tables,"prediction_gain.tsv"))
cat("Saved measured RNA and improvements over the P12 model in",tables,"\n")
