# 25_ring1b/section_25z3_duplicate_sensitivity.R
# Do collapsed templates change the balance of gains and losses?
# Unit    Full peak by library under two counts and three depth conventions.
# Inputs  25x3 direct BAM measurements and corresponding 20b library depths.
# Outputs 25_ring1b/tables/models/direct.rds, all_depths.tsv and direct_summary.tsv.
# From research/R in diffbind run
# Rscript 25_ring1b/section_25z3_duplicate_sensitivity.R

source("25_ring1b/peak_models.R")
out <- "25_ring1b/tables"
models <- file.path(out,"models")
dir.create(models,recursive=TRUE,showWarnings=FALSE)
input <- readRDS(file.path(out,"measurements.rds"))
libraries <- input$libraries
depth <- input$depth
workers <- as.integer(Sys.getenv("BAP1_RING_CORES","3"))
stopifnot(identical(libraries$id,depth$library),identical(libraries$id,input$core_bam$library))

# 25z3.1  See why one denominator cannot serve both counts ----
# Removing duplicates can discard a different fraction in every
# library. Compare that loss to the changes in the full mapped-read
# denominator and to the number of occupied peaks.
totals <- list(mapped=input$core_bam$mapped_reads,all=depth$frag_all_q15,
               dedup=depth$frag_dedup_q15)
print(data.table(depth,reads=totals$mapped,zeros=colSums(input$bam$frag_dedup==0)))

# 25z3.2  Hold the same August pairs and the same regions fixed ----
# The historical code called its second fit autosomal, dropping
# chrX, chrY and chrM but retaining random and unplaced scaffolds.
# Compare it with a strict chr1-19 implementation explicitly.
experiment <- list(
  "3rep_labelled"=list(take=libraries$primary,formula=~cond,contrast=c("cond","mut","ctrl")),
  "3rep_labelled_autosomes"=list(take=libraries$primary,formula=~cond,contrast=c("cond","mut","ctrl")),
  "3rep_strict_autosomes"=list(take=libraries$primary,formula=~cond,contrast=c("cond","mut","ctrl")),
  "all8_mut34_vs_mut12"=list(take=rep(TRUE,8L),formula=~prep+group,contrast=c("group","mutA","mutB")),
  "260810_mut3_vs_mut12"=list(take=libraries$primary,formula=~group,contrast=c("group","mutA","mutB"))
)
no_sex <- !input$peaks$seqnames %in% c("chrX","chrY","chrM")
print(input$peaks[no_sex & !input$autosomes,.N,by=seqnames])
choose_fit <- function(setting) {
  spec <- experiment[[setting$design]]
  rows <- switch(setting$design,"3rep_labelled_autosomes"=no_sex,
                 "3rep_strict_autosomes"=input$autosomes,rep(TRUE,nrow(input$peaks)))
  samples <- design_rows(libraries,spec$take,review=TRUE)
  counts <- input$bam[[setting$counts]][rows,spec$take,drop=FALSE]
  total <- if (setting$norm=="lib") totals[[setting$depth]] else totals$all
  reference <- if (setting$norm=="lib") "geometric" else "rle"
  fit_regions(counts,input$peaks$peak[rows],samples,spec$formula,spec$contrast,total[spec$take],reference)
}
settings <- rbind(CJ(counts=c("frag_all","frag_dedup"),design=names(experiment),
                    norm="lib",depth=names(totals)),
                  CJ(counts=c("frag_all","frag_dedup"),design=names(experiment),
                     norm="rle",depth="peak_ratios"))
fits <- fit_settings(settings,choose_fit,workers)
fits$summary[,peaks:=vapply(fits$models,function(x)nrow(x$value),integer(1L))]
fits$summary[,size_factors:=vapply(fits$models,function(x)
  paste(sprintf("%s=%.3f",names(x$sf),x$sf),collapse=","),character(1L))]
saveRDS(fits,file.path(models,"direct.rds"))

# 25z3.3  Retain matched library sizes or estimate RLE from peaks ----
# Label the all-mapped-read sensitivity separately. The invalid
# combinations, including collapsed counts with full library totals,
# remain available for tracing the original preliminary calculation.
all_depths <- fits$summary
all_depths[,matched:=norm=="rle" | (counts=="frag_all" & depth=="all") |
                              (counts=="frag_dedup" & depth=="dedup")]
summary <- all_depths[matched==TRUE | (counts=="frag_all" & depth=="mapped"),
                      .(counts,design,norm=ifelse(depth=="mapped","lib_mapped_reads",norm),
                        peaks,up,down)]
print(summary[design=="3rep_labelled"])
write_precise(all_depths,file.path(models,"all_depths.tsv"))
write_precise(summary,file.path(models,"direct_summary.tsv"))
cat("Saved direct sensitivity models in",models,"\n")
