# 72_tet_changes/section_72d_active_genes.R
# Which long genes can test whether the two adult perturbations agree?
# Unit: a measured vM25 body or a separate Purkinje valley.
# Inputs: 71b roster, 71d pool labels, 71e shared and split measurements.
# Outputs: 72_tet_changes/tables/{gene_panel,gene_states,gene_sets}.rds,
# gene_selection.tsv.gz, gene_support.tsv, examples.tsv and quartiles.tsv
# Working directory: research/R
# Rscript 72_tet_changes/section_72d_active_genes.R

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/gene_groups.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
regions <- pc_genes()
dna <- gene_order(pc_regions("common"),regions)
split <- pc_regions("split")
pools <- pc_libraries()
long_bp <- 100000L
lower_bp <- 20000L
minimum <- 50L
long_minimum <- 100L
pc_mean <- 10
pc_floor <- 5
gc_mean <- 10

# 1. Separate an unmeasured RNA from a low expression value.
# Methylation support, gene length and both expression decisions
# are visible for each row, including those excluded from the analysis.
genes <- regions %>% mutate(id=dna$id,n=dna$n,
     usable=segment=="body" & clean & n>=minimum,
     long=usable & length>=long_bp & n>=long_minimum,
     shorter=usable & length>=lower_bp & length<long_bp,
     active_pc=coalesce(pc56>=pc_mean & pc56_min>=pc_floor,FALSE),
     active_gc=coalesce(gc56>=gc_mean,FALSE),
     both_assayed=is.finite(gc56) & is.finite(pc56))
selection <- genes %>% select(id,name,chrom,start,end,segment,clean,overlapping_gene,
          n,length,pc56,pc56_min,gc56,active_pc,active_gc,both_assayed,usable,long,shorter,panel,same_span)
print(filter(selection,name %in% c("Itpr1","Grid2","Calb1")))
print(with(filter(genes,long,both_assayed),table(PC=active_pc,GC=active_gc)))
primary <- expression_sets(genes)
print(colSums(as.data.frame(primary)))
saveRDS(genes,file.path(tet_tables,"gene_panel.rds"))
write_precise(selection,file.path(tet_tables,"gene_selection.tsv.gz"))

# 2. M and H are mean 5mCG and 5hmCG percentages. S is their
# sum. R is 100 H / S using the two gene means. A zero S leaves
# R undefined. Even a finite H comparison can then fail the common
# complete-profile screen used in the historical summaries.
states <- pc_changes(dna,shares=TRUE)
example <- genes$name %in% c("Itpr1","Gpr63","Grid2","Calb1","Hoxa1","Hoxa3","Pcp2") |
           genes$segment=="DMV"
keys <- c("chrom","start","end","name","segment","n","clean")
examples <- data.frame(genes[example,keys],states[example, ])
print(head(examples[c("name","segment","n","pcKO_h","baKO_h","pcKO_r","baKO_r")]))
write_precise(examples,file.path(tet_tables,"examples.tsv"))

# 3. For prediction, developmental selection and later measurement
# must use different dyads. In each fold average one female and
# one male per lab group. The Purkinje libraries themselves recur.
halves <- lapply(0:1,function(fold) {
  sample <- gene_order(split[split$fold==fold, ],genes)
  profile <- lab_groups(sample,pools,fold)
  data.frame(pc_changes(profile,shares=TRUE),n=sample$n)
})
stopifnot(all(halves[[1]]$n+halves[[2]]$n==genes$n))
conditions <- list(primary=states,test_0=halves[[1]],test_1=halves[[2]])
panels <- list(primary=primary)
limits <- list()
for (k in 0:1) {
  test <- halves[[k+1L]]
  train <- halves[[2L-k]]
  groups <- trajectory_sets(primary,train,test)
  panels[[paste0("test_",k)]] <- groups$groups
  limits[[k+1L]] <- data.frame(test_fold=k,groups$limits)
}
write_precise(bind_rows(limits),file.path(tet_tables,"quartiles.tsv"))
saveRDS(conditions,file.path(tet_tables,"gene_states.rds"))
saveRDS(panels,file.path(tet_tables,"gene_sets.rds"))

# 4. Keep the unreported groups and count how many rows would
# enter a complete-profile calculation in each fold.
support <- bind_rows(lapply(names(panels),function(panel) {
  valid <- complete.cases(conditions[[panel]])
  bind_rows(lapply(names(panels[[panel]]),function(group) {
    mask <- panels[[panel]][[group]]
    data.frame(panel,group,n_selected=sum(mask),n=sum(mask & valid),
          chromosomes=n_distinct(genes$chrom[mask & valid]),reported=sum(mask & valid)>=10L)
  }))
}))
print(filter(support,!reported))
write_precise(support,file.path(tet_tables,"gene_support.tsv"))
cat("Gene choices and both folds in",tet_tables,"\n")
