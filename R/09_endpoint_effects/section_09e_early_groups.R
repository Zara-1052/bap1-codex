# 09_endpoint_effects/section_09e_early_groups.R
# Does restoring the final gene base change the high-versus-low
# activity comparison? Unit: a gene, then a matched pair of pools.
# Inputs: 07c restored counts, 08a and 08j, 09a,c, 47l P20 signal.
# Outputs: 09_endpoint_effects/tables/early_groups.tsv, early_screen_update.tsv.gz,
# restored_screen_{pools,effects,membership}.tsv.gz and early_group_changes.tsv.
# Working directory: research/R
# Rscript 09_endpoint_effects/section_09e_early_groups.R

suppressPackageStartupMessages(library(dplyr))
source("08_pool_models/paired_models.R")
source("08_pool_models/early_pools.R")
source("shared/quantile_bins.R")
source("shared/precision.R")
tables <- "09_endpoint_effects/tables"
root <- "07_regional_counts/tables"
early <- readRDS("08_pool_models/tables/early_screen.rds")
adult_samples <- read.delim(file.path(root,"adult_samples.tsv"))
design <- readRDS("08_pool_models/tables/designs.rds")$P12$genotype
read_table <- function(name) data.table::fread(name,data.table=FALSE,na.strings="NA")
adult <- read_table(file.path(tables,"gene_equivalence.tsv.gz"))
counts <- filter(readRDS(file.path(root,"adult_genes.rds")),eligible)
first <- filter(readRDS(file.path(root,"P12_genes.rds")),eligible)
p12 <- read_table(file.path(tables,"P12_genes_effects.tsv.gz"))
data.table::setDTthreads(1L)

# 1. The reference review kept every earlier membership fixed and
# compared two adult q-value analyses. A gene can occur once in
# each of the three screens, so this join is many-to-one.
keys <- c("id"="gene_id","source_idx","name","chrom","start","end")
members <- inner_join(early$genes,adult,by=keys,relationship="many-to-one")
stopifnot(nrow(members)==nrow(early$genes),all(members$reverse==members$original_joint))
report <- members %>% group_by(panel,quintile=group) %>%
  summarise(n=n(),old=sum(original_joint),corrected=sum(new_joint),
       m=mean(mc_delta),h=mean(hmc_delta),total=mean(modc_delta),.groups="drop") %>%
  arrange(match(panel,unique(early$genes$panel)),quintile)
print(report)
write_precise(report,file.path(tables,"early_groups.tsv"))

# 2. Trace the early edgeR decision directly through the full re-fit.
# Also repeat the arcsine screen from 08a, supplying restored site
# counts to the variance trend. Retain every eligible gene for BH.
update <- first[c("gene_id","source_idx","chrom","start","end","original_sites","corrected_sites")]
for (mark in c("mc","hmc")) {
  y <- as.matrix(first[paste0(rownames(design),"_",mark)])
  n <- as.matrix(first[paste0(rownames(design),"_total_c")])
  test <- pool_limma(y/n,design,first$corrected_sites,angular=TRUE,screen_fraction=TRUE)
  model <- p12[p12$mark==mark,]
  j <- match(first$row_id,model$row_id)
  stopifnot(!anyNA(j),identical(first$source_idx,model$source_idx[j]))
  update[[paste0(mark,"_arcsine_q")]] <- test$q
  update[[paste0(mark,"_old")]] <- model$original_call[j]
  update[[paste0(mark,"_new")]] <- model$call[j]
  update[[paste0(mark,"_edge_q")]] <- model$q[j]
}
update <- mutate(update,before=mc_old== -1 & hmc_old==1,after=mc_new== -1 & hmc_new==1)
print(table(update$before,update$after))
write_precise(update,file.path(tables,"early_screen_update.tsv.gz"))

# 3. Separate an adult-only revision from revising both stages. Keep
# the release directions and the external P20 measurements fixed.
# They define the question. Only the eligibility, q-values, count
# measurements and adult edgeR calls use the restored intervals here.
g <- read_table("47_progression/tables/switch_genes.tsv.gz")
k <- match(g$id,update$gene_id)
j <- match(g$id,adult$gene_id)
stopifnot(!anyNA(k),!anyNA(j),all(update$source_idx[k]==g$source_idx),
          all(g$chrom==adult$chrom[j] & g$start==adult$start[j] & g$end==adult$end[j]))
restored <- data.frame(g[c("id","name","chrom","start","end","d14")],source_idx=adult$source_idx[j],
                  reverse=adult$new_joint[j],retain=adult$mc_call[j]<0 & adult$hmc_call[j]>0)
selections <- list(historical=g$early_class,
  young_transformed=g$early=="M-H+" & update$mc_arcsine_q[k]<.05 & update$hmc_arcsine_q[k]<.05,
  young_edgeR=g$early=="M-H+" & update$mc_edge_q[k]<.05 & update$hmc_edge_q[k]<.05)
groups <- pooled <- effects <- list()
for (version in c("adult_only","both")) for (panel in names(selections)) {
  old <- filter(early$genes,.data$panel==.env$panel)
  if (version=="adult_only") {
    revised <- restored[match(old$id,restored$id),]
    revised$group <- old$group
  } else {
    revised <- restored[selections[[panel]],]
    revised$group <- quantile_bins(revised$d14,5,drop_duplicates=FALSE)
  }
  rows <- counts[match(revised$source_idx,counts$source_idx),]
  stopifnot(all(rows$gene_id==revised$id))
  y <- pooled_counts(rows,adult_samples$sample_id)
  fit <- compare_groups(revised,y,adult_samples,panel)
  tag <- paste(version,panel)
  groups[[tag]] <- data.frame(version,panel,revised,share_ok=y$share_ok)
  pooled[[tag]] <- data.frame(version,fit$pools)
  effects[[tag]] <- data.frame(version,fit$effects)
}
assignments <- bind_rows(groups)
results <- bind_rows(effects)
write_precise(assignments,file.path(tables,"restored_screen_membership.tsv.gz"))
write_precise(bind_rows(pooled),file.path(tables,"restored_screen_pools.tsv.gz"))
write_precise(results,file.path(tables,"restored_screen_effects.tsv.gz"))

# 4. Report shifts even where the count of calls stays fixed. Changing
# the screen can change a fifth's cutpoint for an otherwise unchanged gene.
old <- early$results
changes <- inner_join(results,old,by=c("panel","mark","group"),suffix=c("_new","_old"),
                      relationship="many-to-one") %>%
  mutate(change=delta_new-delta_old,low_change=lo_new-lo_old,high_change=hi_new-hi_old,
         sign_change=sign(delta_new)!=sign(delta_old),
         interval_change=sign(lo_new)!=sign(lo_old) | sign(hi_new)!=sign(hi_old),
         inside_one_change=(inside_1_p_new<.05)!=(inside_1_p_old<.05))
print(changes %>% group_by(version,panel) %>% summarise(largest=max(abs(change)),
   signs=sum(sign_change),intervals=sum(interval_change),equivalence=sum(inside_one_change),.groups="drop"))
write_precise(changes,file.path(tables,"early_group_changes.tsv"))
cat("Saved fixed-membership and reselected estimates in",tables,"\n")
