# 73_prefix_comparisons/section_73d_response_tails.R
# Do genes with greater adult Bap1 loss of 5hmCG show a different TKO response?
# Unit: a clean long gene expressed in both adult cell types.
# Inputs: 72d gene table, expression groups and both methylation folds.
# Outputs: 73_prefix_comparisons/tables/eligible_genes.rds, cut_points.tsv,
# transfer_genes.tsv.gz, tail_support.tsv and tail_means.tsv
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73d_response_tails.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/transfer_groups.R")
source("shared/precision.R")
genes <- gene_panel()
groups <- selected_genes()$primary
profiles <- gene_states()
train <- profiles$test_0
held <- profiles$test_1
dir.create(transfer_tables,recursive=TRUE,showWarnings=FALSE)

# 1. The weak continuous prediction in 72f prompted this exploratory
# test of the extremes. Here test_0 names the first set of measurements,
# used for training. Retain the alternate dyads and pools for checking.
long <- genes %>% filter(long)
eligible <- genes[groups$long_both,c("id","name","chrom","start","end","length","n","gc56","pc56")]
excluded <- anti_join(long,eligible,by="id")
cat(nrow(eligible),"eligible of",nrow(long),"long genes. Excluded by expression or missing RNA\n")
print(count(excluded,both_assayed,active_gc,active_pc))
print(filter(eligible,name %in% c("Ncoa2","Col19a1","Itpr1","Grid2")))

# 2. Use separate quartiles of each RNA measurement and thirds of
# gene length. A gene can be a strong relative loss in its own cell
# even if some weak-loss genes elsewhere have a more negative effect.
gc <- cut_gene_values(eligible$gc56,4L)
pc <- cut_gene_values(eligible$pc56,4L)
size <- cut_gene_values(eligible$length,3L)
limits <- function(name,bins) data.frame(variable=name,edge=seq_along(bins$breaks)-1L,
                      boundary=bins$breaks,n_equal=bins$at_edge)
cuts <- bind_rows(limits("gc56",gc),limits("pc56",pc),limits("length",size))
eligible$group <- 12L*gc$code+3L*pc$code+size$code
print(cuts)
write_precise(cuts,file.path(transfer_tables,"cut_points.tsv"))

# 3. The training response is adult Bap1 mutant minus control
# in percentage points. Break exact ties in original gene order.
panel <- gene_tails(eligible,train,held)
sizes <- panel %>% group_by(group) %>% summarise(n=n(),ties=n()-n_distinct(train),
            strong=sum(tail=="strong_loss"),weak=sum(tail=="weak_loss"),.groups="drop")
print(panel %>% filter(group==group[name=="Ncoa2"][1]) %>%
     arrange(rank_in_cell) %>% select(id,name,group,rank_in_cell,train,test,tail))
print(count(panel,tail))
saveRDS(panel,file.path(transfer_tables,"eligible_genes.rds"))
export <- panel %>% select(name,chrom,start,end,length,gc56,pc56,train,test,train_pc,test_pc,
                           gc_base,pc_base,group,tail)
write_precise(export,file.path(transfer_tables,"transfer_genes.tsv.gz"))
write_precise(sizes,file.path(transfer_tables,"tail_support.tsv"))

# 4. Check whether the Bap1 ranking persists and inspect remaining
# differences in length and both methylation baselines before using
# these groups to compare held-out Purkinje estimates.
averages <- panel %>% group_by(tail) %>% summarise(genes=n(),
     across(c(length,gc56,pc56,train,test,train_pc,test_pc,gc_base,pc_base),mean),.groups="drop")
print(as.data.frame(averages))
write_precise(averages,file.path(transfer_tables,"tail_means.tsv"))
cat("Training and held-out values saved in",transfer_tables,"\n")
