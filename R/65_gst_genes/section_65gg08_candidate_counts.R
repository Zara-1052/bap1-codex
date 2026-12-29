# 65_gst_genes/section_65gg08_candidate_counts.R
# How many of these candidates have evidence of small total CG change?
# Unit    An exact candidate interval with eight pool measurements if available.
# Inputs  65gg07 keys and 08e historical equivalence and edgeR results.
# Outputs 65_gst_genes/tables/GST_no_mC_count_{reanalysis,model_summary}.tsv,
#         equivalent_totals.tsv and count_exclusions.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg08_candidate_counts.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
records <- query_genes("candidate_records.tsv")
equivalence <- read.delim("08_pool_models/tables/genes_sex_batch_equivalence.tsv.gz",check.names=FALSE)
fits <- read.delim("08_pool_models/historical/genes_sex_batch_models.tsv.gz")
by_region <- c("name","chrom","start","end")
marks <- c("hmc","mc","modc","share")

# 1. A symbol alone may refer to different genomic ranges. Keep the
# same 5mCG representative through the join and retain unmatched rows.
# The count model's q values refer to the whole fitted family.
edge <- filter(fits,method=="edgeR")
all <- equivalence
for (mark_name in marks) {
  this_mark <- edge %>% filter(mark==mark_name) %>% select(source_idx,q)
  names(this_mark)[2] <- paste0("edge_q_",mark_name)
  all <- left_join(all,this_mark,by="source_idx",relationship="one-to-one")
}
linked <- left_join(records,all,by=by_region,relationship="one-to-one")
excluded <- linked %>% filter(is.na(analysis) | !analysis) %>%
  mutate(reason=ifelse(is.na(analysis),"outside count table","failed genomic filter"))
print(table(excluded$reason,excluded$chrom))
print(filter(linked,edge_q_mc<threshold))
write_precise(linked,file.path(gene_out,"GST_no_mC_count_reanalysis.tsv"))
write_precise(excluded,file.path(gene_out,"count_exclusions.tsv"))

# 2. A small change in the sum of 5mCG and 5hmCG requires both signed
# bounds to be supported. A nonsignificant difference in either component
# cannot establish that its magnitude is below a particular margin.
sample_sets <- list(all_recovered=linked,clean_autosomal=filter(linked,analysis))
counts <- function(which,quantity) {
  x <- sample_sets[[which]][[quantity]]
  data.frame(population=which,quantity,n_candidates=length(x),n_finite_test=sum(is.finite(x)),
             n_pass_0.05=sum(x<threshold,na.rm=TRUE))
}
print(counts("clean_autosomal","total_inside_q_1"))
columns <- c("edge_q_mc","edge_q_hmc","edge_q_modc","edge_q_share","total_inside_q_1",
             "total_inside_q_0.5","total_inside_q_2")
summary <- bind_rows(lapply(names(sample_sets),function(which)
    bind_rows(lapply(columns,function(q) counts(which,q)))))
print(summary)
write_precise(summary,file.path(gene_out,"equivalent_totals.tsv"))
write_precise(filter(summary,quantity %in% columns[1:5]),
              file.path(gene_out,"GST_no_mC_count_model_summary.tsv"))
cat("Saved",nrow(linked),"candidate interval records and both count populations in",gene_out,"\n")
