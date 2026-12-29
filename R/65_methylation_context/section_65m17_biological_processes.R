# 65_methylation_context/section_65m17_biological_processes.R
# Do enriched biological processes persist after restricting the background to tested genes?
# Unit    One GO biological process and a named gene set.
# Inputs  65m16 Entrez sets and probability draws, local org.Mm.eg.db and GO.db.
# Outputs 65_methylation_context/tables/go_{terms.rds,summary,top_terms,alternate_top,
#         related,related_top,selection_effect}.tsv and go_annotations.rds.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m17_biological_processes.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/biological_process.R")
sets <- readRDS(file.path(tables,"go_inputs.rds"))
draws <- readRDS(file.path(tables,"go_draws.rds"))
primary <- sets$primary
alternate <- sets$alternate
neuronal <- "synap|neuron|axon|dendrit|neurotransmitter"
broad <- paste0(neuronal,"|nervous system")
cat("Mouse annotation",as.character(packageVersion("org.Mm.eg.db")),
    "GO",as.character(packageVersion("GO.db")),"\n")
catalog <- process_genes()
saveRDS(catalog,file.path(tables,"go_annotations.rds"))

# 1. Fix the query, then change only the universe. Even a tested
# gene may have no biological-process annotation. Compare the actual
# numerator and denominator of each ratio after annotation.
models <- list()
models$lab_default <- process_test(primary$lab,catalog)
models$lab_tested <- process_test(primary$lab,catalog,primary$universe)
models$edge_tested <- process_test(primary$edge,catalog,primary$universe)
top <- top_processes(models$lab_default)
called <- function(model) with(model$values,ID[significant])
top$sig_tested_universe <- top$ID %in% called(models$lab_tested)
top$sig_edger_tested_universe <- top$ID %in% called(models$edge_tested)
print(head(top))

# 2. The original sampling matched the number of entries per coverage
# decile. Compare the first three draws under both backgrounds.
hits <- matrix(FALSE,nrow(top),length(draws$primary))
for (k in seq_along(draws$primary)) {
  query <- draws$primary[[k]]
  label <- paste0("matched_",k)
  models[[label]] <- process_test(query,catalog,primary$universe)
  hits[,k] <- top$ID %in% called(models[[label]])
  if (k<=3L) models[[paste0(label,"_default")]] <- process_test(query,catalog)
}
top$frac_matched_random_sig_tested_universe <- rowMeans(hits)

# 3. The independent analysis used the package's inclusive cutoffs.
# Repeat all five comparisons from the second query definition.
models$all_chromosomes <- process_test(alternate$all,catalog,inclusive=TRUE)
models$auto <- process_test(alternate$autosomal,catalog,inclusive=TRUE)
models$auto_tested <- process_test(alternate$autosomal,catalog,alternate$universe,inclusive=TRUE)
models$other_draw <- process_test(alternate$sample,catalog,alternate$universe,inclusive=TRUE)
models$other_default <- process_test(alternate$sample,catalog,inclusive=TRUE)
independent <- top_processes(models$auto)
independent$in_C <- independent$ID %in% called(models$auto_tested)
independent$in_D <- independent$ID %in% called(models$other_draw)
summary <- bind_rows(lapply(names(models),function(label) {
  m <- models[[label]]
  data.frame(analysis=label,entries=length(m$genes),mapped=length(unique(m$genes)),
             process_genes=m$drawn,background=m$eligible,terms=nrow(m$values),calls=length(called(m)))
}))
print(summary)
saveRDS(models,file.path(tables,"go_terms.rds"))
write_precise(summary,file.path(tables,"go_summary.tsv"))
write_precise(top,file.path(tables,"go_top_terms.tsv"))
write_precise(independent,file.path(tables,"go_alternate_top.tsv"))

# 4. Match the two published description searches. These are
# descriptive labels on already selected terms. GO terms overlap.
related <- examples <- list()
for (name in c("lab_default","lab_tested","auto_tested")) {
  d <- models[[name]]$values
  q <- d[d$significant,]
  take <- if (name=="auto_tested") grepl(neuronal,q$Description,ignore.case=TRUE) else
                                    grepl(broad,q$Description)
  related[[name]] <- data.frame(model=name,called=nrow(q),terms=sum(take))
  examples[[name]] <- data.frame(model=name,head(q[take,],8))
}
print(bind_rows(related))
write_precise(bind_rows(related),file.path(tables,"go_related.tsv"))
write_precise(bind_rows(examples),file.path(tables,"go_related_top.tsv"))
comparison <- full_join(models$lab_tested$values,models$auto_tested$values,by="ID",
                        suffix=c("_count","_bed"),relationship="one-to-one")
write_precise(filter(comparison,is.na(significant_count) | is.na(significant_bed) |
                      significant_count!=significant_bed),file.path(tables,"go_selection_effect.tsv"))
cat("Saved",length(models),"complete test families in",tables,"\n")
