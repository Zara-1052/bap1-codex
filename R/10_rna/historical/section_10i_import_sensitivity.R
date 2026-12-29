# 10_rna/historical/section_10i_import_sensitivity.R
# Which estimates would be affected by reusing the early or adult filenames?
# Unit    Gene within one age, same libraries, two import populations.
# Inputs  10d full and P11–12-only imports, 10h adult-only import.
# Outputs 10_rna/historical/import_{differences.tsv.gz,lengths.tsv,
#         responses.tsv.gz,summary.tsv,decisions.tsv,example.tsv}.
# From research/R in cleave run   Rscript 10_rna/historical/section_10i_import_sensitivity.R
#
# An earlier program could write the same age-specific filenames after
# different imports. Quantify the consequences without replacing either.

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
main <- "10_rna/tables"
out <- "10_rna/historical"
adult_only <- file.path(out,"adult_import")
levels <- c("p12","adult")
samples <- read.delim(file.path(main,"public_rnaseq_biology.tsv"))
cutoff <- .05
minimum_fold <- 1.5
read_estimate <- function(directory,cohort,result) {
  path <- file.path(directory,paste0("salmon_",cohort,"_",result,".tsv"))
  x <- read.delim(path,check.names=FALSE)
  stopifnot(!anyDuplicated(x$gene_id))
  x
}

# 1. Compare only common columns. A changed imputed length when a
# gene has no abundance can affect a model even with the same fragments.
full_length <- read_estimate(main,"all","gene_effective_lengths")
full_count <- read_estimate(main,"all","estimated_gene_fragments")
full_abundance <- read_estimate(main,"all","gene_tpm")
stopifnot(identical(full_count$gene_id,full_length$gene_id),
          identical(full_count$gene_id,full_abundance$gene_id))
different <- summaries <- list()
for (age in levels) {
  folder <- if (age=="adult") adult_only else main
  assayed <- samples$accession[samples$stage==age]
  length_estimate <- read_estimate(folder,age,"gene_effective_lengths")
  fragments <- read_estimate(folder,age,"estimated_gene_fragments")
  abundance <- read_estimate(folder,age,"gene_tpm")
  for (x in list(length_estimate,fragments,abundance)) {
    stopifnot(identical(x$gene_id,full_count$gene_id),identical(names(x)[-1L],assayed))
  }
  for (id in assayed) {
    drift <- data.frame(stage=age,accession=id,gene_id=fragments$gene_id,
        fragments=fragments[[id]],tpm=abundance[[id]],separate=length_estimate[[id]],joint=full_length[[id]],
        delta_count=fragments[[id]]-full_count[[id]],delta_tpm=abundance[[id]]-full_abundance[[id]])
    drift$delta_length <- drift$separate-drift$joint
    use <- drift$delta_length!=0 | drift$delta_count!=0 | drift$delta_tpm!=0
    different[[id]] <- drift[use,]
    summaries[[id]] <- data.frame(stage=age,accession=id,genes=nrow(drift),
       changed_counts=sum(drift$delta_count!=0),changed_tpm=sum(drift$delta_tpm!=0),
       changed_lengths=sum(drift$delta_length!=0),
       changed_at_positive=sum(drift$delta_length!=0 & drift$tpm>0),
       max_length_bp=max(abs(drift$delta_length)))
  }
}
cells <- bind_rows(different)
lengths <- bind_rows(summaries)
print(lengths)
print(head(arrange(cells,desc(abs(delta_length)))))
write_precise(cells,file.path(out,"import_differences.tsv.gz"))
write_precise(lengths,file.path(out,"import_lengths.tsv"))

# 2. Keep the original DESeq2 tests and their own BH families.
# Preserve missing Wald estimates and adjusted p-values separately.
paired_results <- function(age,design) {
  label <- paste0(design,"_genes")
  joint <- read_estimate(main,if (age=="p12") "p12_all_import" else "adult",label)
  separate <- read_estimate(if (age=="p12") main else adult_only,age,label)
  stopifnot(identical(separate$gene_id,joint$gene_id),
     identical(separate$gene_symbol,joint$gene_symbol))
  a <- data.frame(stage=age,design,gene_id=joint$gene_id,name=joint$gene_symbol,
       tested_joint=joint$in_model,tested_separate=separate$in_model,
       effect_joint=joint$log2FoldChange,effect_separate=separate$log2FoldChange,
       se_joint=joint$lfcSE,se_separate=separate$lfcSE,p_joint=joint$pvalue,p_separate=separate$pvalue,
       q_joint=joint$padj,q_separate=separate$padj)
  a %>% mutate(delta_effect=effect_separate-effect_joint,delta_q=q_separate-q_joint,
    hit_joint=is.finite(q_joint) & q_joint<cutoff,
    hit_separate=is.finite(q_separate) & q_separate<cutoff,
    fold_joint=hit_joint & abs(effect_joint)>log2(minimum_fold),
    fold_separate=hit_separate & abs(effect_separate)>log2(minimum_fold))
}
responses <- bind_rows(paired_results("p12","adjusted"),paired_results("p12","unadjusted"),
              paired_results("adult","adjusted"),paired_results("adult","unadjusted"))
effects <- responses %>% group_by(stage,design) %>%
  summarise(genes=n(),tested=sum(tested_joint),eligibility_changes=sum(tested_joint!=tested_separate),
     effect_missing=sum(is.na(effect_joint)!=is.na(effect_separate)),
     q_missing=sum(is.na(q_joint)!=is.na(q_separate)),
     effect_changes=sum(delta_effect!=0,na.rm=TRUE),
     largest_log2=max(abs(delta_effect),na.rm=TRUE),largest_q=max(abs(delta_q),na.rm=TRUE),
     sign_changes=sum(sign(effect_joint)!=sign(effect_separate),na.rm=TRUE),
     hits_joint=sum(hit_joint),hits_separate=sum(hit_separate),
     hits_fold_joint=sum(fold_joint),hits_fold_separate=sum(fold_separate),
     gained=sum(!hit_joint & hit_separate),lost=sum(hit_joint & !hit_separate),
     fold_call_changes=sum(fold_joint!=fold_separate),.groups="drop")
print(as.data.frame(effects))
print(head(filter(responses,hit_joint!=hit_separate | fold_joint!=fold_separate)))
print(subset(responses,name=="Dnmt1" & design=="adjusted"))
write_precise(responses,file.path(out,"import_responses.tsv.gz"))
write_precise(effects,file.path(out,"import_summary.tsv"))
cat("Saved changes after importing only the tested age in",out,"\n")

# 3. Look at the genes crossing either threshold and then trace
# the largest early coefficient change, including its zeros. A large
# movement of one estimate need not imply a change in adjusted calls.
decisions <- responses %>% filter(hit_joint!=hit_separate | fold_joint!=fold_separate)
write_precise(decisions,file.path(out,"import_decisions.tsv"))
early <- subset(responses,stage=="p12" & design=="adjusted")
example <- early[which.max(abs(early$delta_effect)),]
separate <- read_estimate(main,"p12","gene_effective_lengths")
whole <- read_estimate(main,"p12_all_import_adjusted","normalized_counts")
single <- read_estimate(main,"p12_adjusted","normalized_counts")
trace <- subset(samples,stage=="p12",select=c("accession","public_name","condition","age_days","sex"))
profile <- function(x) {
  i <- match(example$gene_id,x$gene_id)
  stopifnot(!is.na(i))
  as.numeric(x[i,trace$accession])
}
trace$gene_id <- example$gene_id
trace$name <- example$name
trace$fragments <- profile(full_count)
trace$tpm <- profile(full_abundance)
trace$length_bp_joint <- profile(full_length)
trace$length_bp_separate <- profile(separate)
trace$normalized_joint <- profile(whole)
trace$normalized_separate <- profile(single)
print(example)
print(trace[c("public_name","fragments","length_bp_joint","length_bp_separate")])
write_precise(trace,file.path(out,"import_example.tsv"))
cat(nrow(decisions),"changed decisions. Saved one complete early profile in",out,"\n")
