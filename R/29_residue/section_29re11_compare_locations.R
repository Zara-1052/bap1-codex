# 29_residue/section_29re11_compare_locations.R
# Are the sites with reproducible changes exceptional relative to the promoters of the same genes?
# Unit    an arm contrast per chromatin library and location in the 701 positional genes
# Inputs  29re08 fixed-width and interior rates, 29re09 gene weights
# Outputs 29_residue/tables/ gene marker effects and individual library scores by version
# From research/R in mariner_env run
# Rscript 29_residue/section_29re11_compare_locations.R

library(data.table)
setDTthreads(1L)
source("29_residue/location_contrasts.R")
out <- residue_root
measured <- readRDS(file.path(out,"gene_profiles.rds"))
main <- c("early","adult","ac","me1")
d <- selected_gene("initial")[at_701==TRUE]
stopifnot(identical(d$ensembl,measured$ensembl))
draws <- chromosome_draws(d$chrom)

# 29re11.1  Inspect the matched H3K27me3 comparison before generalizing ----
# A negative local-minus-promoter contrast means a smaller
# group difference locally. The two measurements come from the
# same gene cohort and the same condition-specific libraries.
weights <- fread(file.path(out,"residue_genes_initial_weights.tsv.gz"))
chosen <- weights[population=="located" & selection=="confirmed" & reference=="others" & method=="matched"]
stopifnot(identical(chosen$id,d$id10))
mass <- chosen$higher-chosen$comparison
adult <- measured$profiles$adult
local <- colSums(log2(adult$values$local+.025)*mass)
promoter <- colSums(log2(adult$values$tss+.025)*mass)
print(cbind(adult$meta[,.(key,condition)],local=local,tss=promoter,difference=local-promoter))
print(reference_fit(local-promoter,adult$meta)$row)

# 29re11.2  Fit all location and age contrasts on identical arm assignments ----
# Every marker contributes a log ratio of weighted rates and
# a difference in mean log rates. Only H3K27me3 has both ages.
# The extended version adds H2AK119ub as a fragment readout.
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_genes_",phase,"_"))
  groups <- split(fread(paste0(prefix,"weights.tsv.gz"))[population=="located"],by=gene_key)
  use <- if (phase=="initial") main else c(main,"ub")
  results <- list()
  for (id in names(groups)) {
    g <- groups[[id]]
    stopifnot(identical(g$landmark,d$landmark),identical(g$id,d$id10))
    w <- as.matrix(g[,.(higher,comparison)])
    results[[id]] <- gene_marker_contrasts(d,measured$profiles[use],w,draws,g[1L,..gene_key])
  }
  models <- rbindlist(lapply(results,"[[","estimates"))
  library <- rbindlist(lapply(results,"[[","library"))
  print(models[selection=="confirmed" & method=="matched" & scale=="meanlog" & assay %in% c("ac","adult"),
         .(assay,area,estimate,low,high,chr_low,chr_high)])
  write_precise(models,paste0(prefix,"markers.tsv"))
  write_precise(library,paste0(prefix,"marker_libraries.tsv.gz"))
  cat(phase,nrow(models),"location estimates and",nrow(library),"library scores in",out,"\n")
}
