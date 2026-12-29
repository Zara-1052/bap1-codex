# 68_tissues/section_68nt09_match_the_endpoint.R
# Does comparing windows at similar final modification remove the H slope difference?
# Unit: loss versus gain or stability at matched late levels, by tissue and screen.
# Inputs: 68nt08 five-point band products and 68nt07 independent estimates.
# Outputs: tables/endpoint_matches.tsv.gz, endpoint_support.tsv, endpoint_key.tsv and endpoint_summary.tsv.
# Working directory: research/R
# Rscript 68_tissues/section_68nt09_match_the_endpoint.R

suppressPackageStartupMessages(library(dplyr))
source("68_tissues/endpoint_effects.R")
input <- readRDS(file.path(tissue_tables,"endpoint_moments.rds"))
index <- input$index
widths <- c(5L,10L,100L)
support <- report <- list()

# 1. Require all 19 chromosomes in each tissue and screen. The same
# screening total that identifies a loss defines its matching bin.
for (tissue in c("cortex","cerebellum")) {
  selections <- setNames(lapply(age_screens,function(key) {
    i <- which(index$tissue==tissue & index$split==key)
    stopifnot(identical(index$chrom[i],autosomes))
    values <- input$values[i]
    full <- Reduce("+",values)
    c(list(full),lapply(values,function(z) full-z))
  }),age_screens)
  for (width in widths) for (reference in c("gain","stable")) {
    paired <- lapply(selections,paired_endpoint,other=reference,width=width)
    for (key in names(paired)) {
      support[[length(support)+1L]] <- data.frame(tissue,width,split=key,reference,
                  arm=c("loss",reference),paired[[key]]$counts,row.names=NULL)
    }
    # 2. Differences are paired by both split and omission. h_late
    # is measured in independent controls. Keeping it in the dyad
    # table lets us assess the remaining imbalance in percentage points.
    for (kind in c("dyad","strand")) {
      loss <- lapply(paired,function(pair) fit_rows(pair$loss,kind))
      ref <- lapply(paired,function(pair) fit_rows(pair$reference,kind))
      tests <- setNames(list(loss,ref,Map("-",loss,ref)),c("loss",reference,"loss_minus_reference"))
      for (arm in names(tests)) {
        values <- tests[[arm]]
        result <- data.frame(tissue,width,kind,reference,arm,metric=colnames(values[[1]]),
                             summarize_screens(values))
        if (kind=="strand") result <- result[!result$metric %in% endpoint_states,]
        report[[length(report)+1L]] <- result
      }
    }
  }
}
counts <- bind_rows(support)
results <- bind_rows(report)
headline <- results %>% filter(width==5,arm=="loss_minus_reference",
     metric %in% c(endpoint_states,"TM_ACE_H","TM_nanopore_H","mean_ACE_H","mean_nanopore_H")) %>%
  select(-width,-arm)
write_precise(counts,file.path(tissue_tables,"endpoint_support.tsv"))
write_precise(results,file.path(tissue_tables,"endpoint_matches.tsv.gz"))
write_precise(headline,file.path(tissue_tables,"endpoint_key.tsv"))

# 3. Make the attenuation comparison visible. One broad band must
# reproduce the independently estimated unbalanced cortical and
# cerebellar screen-specific loss effects from 68nt07.
baseline <- data.table::fread(file.path(tissue_tables,"cortex.tsv.gz"),data.table=FALSE)
same <- results %>% filter(width==100,arm=="loss",metric %in% c("TM_ACE_H","TM_nanopore_H")) %>%
   mutate(group=ifelse(tissue=="cortex","Li_split_loss","Cb_loss"),measure=sub("^TM_","",metric)) %>%
   left_join(filter(baseline,version=="neuron",estimate=="common_TM") %>%
               select(group,kind,measure,unbalanced=value),by=c("group","kind","measure"),relationship="many-to-one")
# Both reference arms reproduce each of the eight unbalanced effects.
stopifnot(nrow(same)==16L,all(table(same$tissue,same$kind,same$reference,same$metric)==1L),
          max(abs(same$value-same$unbalanced))<1e-8)
write_precise(same,file.path(tissue_tables,"endpoint_unmatched.tsv"))
summary <- results %>% filter(arm=="loss_minus_reference",
     (tissue=="cortex" & metric=="TM_ACE_H") | (tissue=="cerebellum" & metric=="TM_nanopore_H") |
      metric=="h_late") %>% select(tissue,reference,kind,metric,width,value) %>%
   tidyr::pivot_wider(names_from=width,values_from=value,names_prefix="width_")
print(summary)
write_precise(summary,file.path(tissue_tables,"endpoint_summary.tsv"))
cat("Saved",nrow(results),"matched estimates and",nrow(counts),"support records in",tissue_tables,"\n")
