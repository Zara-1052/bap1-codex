# Rscript verification/rna/check_29r_precision.R
# Isolate the signal computation by restoring the input precision of
# 29c16–17. The genes, counts and selection logic stay in R.
library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
folder <- "29_within_rna/tables"
archive <- "../investigations/polycomb/results"
replay <- "verification/rna/iterations/29_within/models"
out <- "verification/rna/iterations/29_within"
profiles <- readRDS("29_coding/tables/profiles_initial_map30.rds")
d <- profiles$blocks
rna <- rna_input(d,folder)
observed <- fread(file.path(folder,"gene_contributions.tsv.gz"))
weights <- fread(file.path(folder,"within_rna_weights.tsv.gz"))
source_genes <- fread(file.path(replay,"contributions.tsv.gz"))
source_keys <- fread(file.path(replay,"keys.tsv"))
source_weights <- fread(file.path(replay,"input_weights.tsv.gz"))
np <- reticulate::import("numpy",convert=FALSE)
native_sum <- function(w) as.numeric(reticulate::py_to_r(np$sum(w)))
rows <- list()
for (tag in c("k36","me1")) {
  original_pairs <- nominated_pairs(d,tag,archive)
  current_pairs <- nominated_pairs(d,tag)
  stopifnot(identical(original_pairs$id,current_pairs$id),
            all(original_pairs$high==current_pairs$high),all(original_pairs$low==current_pairs$low),
            identical(original_pairs$split,current_pairs$split))
  panels <- assay_panels(profiles,rna,tag)
  for (limit in c(5000L,10000L,15000L)) {
    historical <- supported_positions(d,rna$blocks,original_pairs,limit,total_weight=native_sum)$w
    from_current <- supported_positions(d,rna$blocks,current_pairs,limit,total_weight=native_sum)$w
    direct <- restore_positions(d,weights[driver==tag & minimum_bp==limit])
    prior <- restore_positions(d,source_weights[driver==tag & minimum_bp==limit])
    for (version in c("historical","from_current","direct")) {
      w <- get(version)
      g <- gene_terms(d,w)
      for (j in which(source_keys$driver==tag & source_keys$minimum_bp==limit)) {
        key <- source_keys[j]
        ref <- source_genes[index==j]
        current <- observed[index==j]
        stopifnot(identical(ref$id,current$id),identical(ref$id,g$genes$id))
        matrix <- panels[[key$source]]$data[[key$measure]]
        a <- g$sum_by(w[,1L]*matrix)
        b <- g$sum_by(w[,2L]*matrix)
        value <- ordered_change((a-b)/g$genes$mass)
        changed <- sign(value)!=sign(ref$local_difference)
        rows[[length(rows)+1L]] <- cbind(key,data.table(index=j,version,
            n=length(value),largest_weight=max(abs(prior-w)),largest=max(abs(value-ref$local_difference)),
            changes=sum(changed),largest_changed=max(c(0,abs(value[changed]),abs(ref$local_difference[changed]))),
            vs_current=sum(sign(value)!=sign(current$local_difference))))
      }
    }
  }
}
diagnostic <- rbindlist(rows)
print(diagnostic[,.(models=.N,weight=max(largest_weight),largest=max(largest),changes=sum(changes),
      largest_changed=max(largest_changed),vs_current=sum(vs_current)),by=version])
write_precise(diagnostic,file.path(out,"precision.tsv"))
