# Rscript verification/external/trace_46q.R
# Can we isolate the three original discrepancies to measurements or
# transformations? Precomputed columns are used for diagnosis here only.
source("46_ring_dna/balance_terms.R")
source("verification/core/compare.R")
source("shared/precision.R")
old <- "verification/external/iterations/46q_initial"
released <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna/properties.parquet")
checks <- read_tsv(file.path(old,"46q_stops.tsv"))
inputs <- list(released=read_parquet(released),first=readRDS(file.path(old,"properties.rds")),
             fresh=readRDS("46_ring_dna/tables/properties.rds"))
runs <- list()
for (i in seq_len(nrow(checks))) {
  row <- checks[i,]
  for (name in names(inputs)) {
    x <- inputs[[name]]
    group <- matching_population(x,row$panel,row$comparison)
    z <- balance_variables(x[group$index,],row$comparison,row$select)
    m <- z$values[z$sets[[row$model]]]
    if (name=="released") baseline <- m
    fit <- fit_overlap(m,group$case)
    different <- vapply(names(m),function(field) sum(m[[field]]!=baseline[[field]]),numeric(1))
    runs[[length(runs)+1L]] <- data.frame(row[1:5],input=name,unequal=sum(different),
        changed_columns=paste(names(which(different>0)),collapse=","),iterations=fit$solver$iterations,
        gradient=fit$solver$gradient,reference_gradient=row$gradient_archive,
        success=fit$solver$success,expected=row$optimizer_ok_archive)
  }
}
out <- do.call(rbind,runs)
print(out[,!names(out) %in% "changed_columns"])
write_precise(out,"verification/external/46q_input_trace.tsv")
