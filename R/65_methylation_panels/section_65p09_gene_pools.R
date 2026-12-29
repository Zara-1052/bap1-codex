# 65_methylation_panels/section_65p09_gene_pools.R
# Does the active versus repressed difference hold in all four pool pairs?
# Unit    An autosomal gene-body DMR matched to an interval of 07c counts.
# Inputs  65p04 gene states, 07c counts, 08a edgeR and 09a restored tests.
# Outputs 65_methylation_panels/tables/ gene_pool_states.tsv, gene_pool_links.tsv.gz,
#         gene_pool_omissions.tsv, gene_pool_restored.tsv, edge_call_changes.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p09_gene_pools.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/pool_fractions.R")
labels <- read_panel_file("dmr_states.rds")$gene_mc
genes <- pool_genes()
edge <- edge_genes()
updated <- readRDS("07_regional_counts/tables/adult_genes.rds")
effects <- read.delim("09_endpoint_effects/tables/adult_genes_effects.tsv.gz")
key <- c("chrom","start","end","name")

# 1. Both modifications are now measured at the same 5mC-selected
# coordinates. The original count release was limited to autosomes.
# Check unmatched records in both directions before taking their intersection.
body <- labels %>% transmute(chrom=chr,start,end,name=gene,chromatin_state,state_bed)
outside <- bind_rows(anti_join(body,genes,by=key) %>% mutate(reason="no count release"),
    anti_join(genes,body,by=key) %>% select(all_of(key)) %>% mutate(reason="no selected gene"))
print(with(outside,table(reason,chrom)))
stopifnot(!any(outside$chrom[outside$reason=="no count release"] %in% mouse_autosomes))
write_precise(outside,file.path(panel_dir,"gene_pool_omissions.tsv"))
joined <- inner_join(body,genes,by=key,relationship="one-to-one")
print(head(select(joined,all_of(key),source_idx,chromatin_state,analysis)))
write_precise(select(joined,source_idx,all_of(key),chromatin_state,state_bed,analysis),
              file.path(panel_dir,"gene_pool_links.tsv.gz"))

# 2. The model denominator is narrower than the observed-pair denominator.
# Use the fitted beta sign for significant calls. Each observed difference
# uses the two pools' fractions and then receives equal gene weight.
state_pairs <- function(records,models) {
  by_state <- lapply(c(state_order,"ALL"),function(label) {
    d <- if (label=="ALL") records else records[records$chromatin_state==label,]
    eligible <- d$source_idx[d$analysis]
    row <- data.frame(chromatin_state=label,n_joined=nrow(d),n_edgeR_analysis_set=length(eligible))
    for (mark in marks) {
      fit <- models[models$mark==mark & models$source_idx %in% eligible,]
      stopifnot(nrow(fit)==length(eligible))
      row[[paste0(mark,"_edgeR_pct_up_of_tested")]] <- 100*mean(fit$q<alpha & fit$beta>0)
      row[[paste0(mark,"_edgeR_pct_down_of_tested")]] <- 100*mean(fit$q<alpha & fit$beta<0)
      for (pair in pair_ids) {
        x <- paired_change(d,pair,mark)
        row[[paste0(mark,"_mean_diff_pp_pair_",pair)]] <- mean(x,na.rm=TRUE)
      }
    }
    row
  })
  bind_rows(by_state)
}
historical <- state_pairs(joined,edge)
print(historical)
write_precise(historical,file.path(panel_dir,"gene_pool_states.tsv"))

# 3. Restore the gene endpoint and use the 09a refits. Preserve the
# old integer key for tracing contributions. Compare at fixed 5mC
# representatives to isolate the endpoint change from symbol selection.
clean_keys <- joined %>% select(source_idx,all_of(key),analysis,state_bed)
corrected <- inner_join(clean_keys,updated %>% filter(archived) %>% select(-any_of("analysis")),
                      by=c("source_idx",key),relationship="one-to-one") %>%
  mutate(chromatin_state=state_bed)
stopifnot(identical(corrected$source_idx,joined$source_idx),
          identical(corrected$analysis,corrected$eligible_mask))
retested <- effects %>% filter(mark %in% marks) %>%
  inner_join(select(corrected,source_idx,chromatin_state,analysis,name),by="source_idx",
             relationship="many-to-one")
changed <- filter(retested,call!=original_call)
print(with(changed,table(mark,chromatin_state,analysis)))
restored <- state_pairs(corrected,retested)
print(restored[1:2,])
write_precise(restored,file.path(panel_dir,"gene_pool_restored.tsv"))
write_precise(changed,file.path(panel_dir,"edge_call_changes.tsv"))
cat("Saved",nrow(joined),"matched records and",nrow(changed),"altered calls in",panel_dir,"\n")
