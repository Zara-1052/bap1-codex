# 15_cell_identity/section_15c_granule_specificity.R
# How specific is a gene's expression to granule cells within an animal?
# Unit    Gene within one donor and one granule-state definition
# Inputs  15a granule and other-cell UMI totals, 15b normal developmental contrasts
# Outputs 15_cell_identity/tables/sepp_specificity*.tsv* and sepp_gene_reference.tsv.gz
# From research/R in cleave run   Rscript 15_cell_identity/section_15c_granule_specificity.R

suppressPackageStartupMessages(library(dplyr))
out <- "15_cell_identity/tables"
minimum_cells <- 25L
read_data <- function(name) read.delim(file.path(out,name),check.names = FALSE,quote = "")
write_data <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),num_threads = 1,na = "")
  cat(sprintf("%s   %d rows\n",name,nrow(x)))
}
granule <- read_data("sepp_pseudobulk_samples.tsv")
other <- read_data("sepp_other_samples.tsv")
counts <- read_data("sepp_pseudobulk_counts.tsv.gz")
other_counts <- read_data("sepp_other_counts.tsv.gz")
annotation <- read_data("sepp_gene_annotation.tsv.gz")
normal <- read_data("sepp_normal_development.tsv.gz")
stopifnot(identical(counts$gid,other_counts$gid),identical(counts$gid,annotation$gid))

# 15c.1  Compare within a donor, never between pooled donors
# Keep the more differentiated and mixed granule definitions separate.
# The non-granule denominator excludes all GC and ambiguous GC/UBC labels.
states <- c("all_GC","GC_defined","GC_diff_2")
matched <- granule %>% filter(state %in% states) %>%
  left_join(other,by = c("stage","donor"),relationship = "many-to-one",suffix = c("_gc","_other")) %>%
  arrange(stage,donor,match(state,states))
excluded <- filter(matched,n_nuclei_gc < minimum_cells | n_nuclei_other < minimum_cells)
eligible <- filter(matched,n_nuclei_gc >= minimum_cells,n_nuclei_other >= minimum_cells)
print(eligible[c("stage","donor","state","n_nuclei_gc","n_nuclei_other")])
write_data(excluded,"sepp_specificity_excluded.tsv")

# Convert each side to CPM using its own total. Average log differences
# across animals only after constructing the within-animal contrast.
records <- list()
for (i in seq_len(nrow(eligible))) {
  m <- eligible[i, ]
  a <- counts[[m$sample_gc]]
  b <- other_counts[[m$sample_other]]
  stopifnot(sum(a) == m$total_counts_gc,sum(b) == m$total_counts_other)
  gc_cpm <- 1e6 * a / sum(a)
  other_cpm <- 1e6 * b / sum(b)
  records[[i]] <- data.frame(stage = m$stage,donor = m$donor,state = m$state,
    gid = counts$gid,gc_cpm,other_cpm,specificity = log2(gc_cpm+1) - log2(other_cpm+1))
}
by_donor <- bind_rows(records)
qc <- eligible %>% transmute(stage,donor,state,gc_nuclei = n_nuclei_gc,other_nuclei = n_nuclei_other,
                             gc_total_counts = total_counts_gc,other_total_counts = total_counts_other)
write_data(by_donor,"sepp_specificity_donors.tsv.gz")
write_data(qc,"sepp_specificity_samples.tsv")
stopifnot(!anyDuplicated(by_donor[c("stage","state","gid","donor")]))
# Use one equal-weight contribution per donor. Sorting the keys after
# grouping preserves the age, state and gene order.
classes <- by_donor %>% group_by(stage,state,gid) %>%
  summarise(n_donors = n(),mean_gc_cpm = mean(gc_cpm),mean_other_cpm = mean(other_cpm),
            min_specificity = min(specificity), max_specificity = max(specificity),
            specificity = mean(specificity),.groups = "drop") %>% relocate(specificity,.after = mean_other_cpm)
write_data(classes,"sepp_specificity.tsv.gz")

# 15c.2  Make the independent covariates available for the Bap1 comparisons
# An absent edgeR row is an unavailable measurement, not a zero effect.
gene_reference <- annotation
for (name in sort(unique(normal$contrast),method = "radix")) {
  fields <- c("gid","logFC","low_cpm","high_cpm","mean_log_difference","FDR")
  if (name == "adult_vs_P14_defined") {
    fields <- c(fields,"v2_only_mean_log_difference","v3_only_mean_log_difference")
  }
  subset <- normal[normal$contrast == name,fields]
  names(subset)[-1] <- paste0(name,"_",fields[-1])
  gene_reference <- left_join(gene_reference,subset,by = "gid",relationship = "one-to-one")
}
for (age in c("P14","P7","adult (9 weeks)")) for (subtype in c("GC_defined","all_GC")) {
  label <- if (age == "adult (9 weeks)") "adult" else age
  covariates <- classes %>% filter(stage == age,state == subtype) %>%
    select(gid,mean_gc_cpm,mean_other_cpm,specificity,min_specificity,max_specificity,n_donors)
  if (!nrow(covariates)) next
  names(covariates)[-1] <- paste(label,subtype,names(covariates)[-1],sep = "_")
  gene_reference <- left_join(gene_reference,covariates,by = "gid",relationship = "one-to-one")
}
print(filter(gene_reference,symbol %in% c("Gabra6","Eomes","Brd4","Etv1")) %>%
        select(symbol,adult_GC_defined_specificity,P7_all_GC_specificity,P14_all_GC_specificity))
write_data(gene_reference,"sepp_gene_reference.tsv.gz")
