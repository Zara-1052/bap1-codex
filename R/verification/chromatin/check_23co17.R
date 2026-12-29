# verification/chromatin/check_23co17.R
# Run from research/R with Rscript verification/chromatin/check_23co17.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Require exact facet, label and decision membership. Verify the
# underlying adjusted P values against the 23co09 comparisons.
d <- fread(file.path(difference,"normalization_peak_decisions.tsv.gz"))
models <- fread(file.path(difference,"normalization_peak_models.tsv"))
scatter <- fread(file.path(difference,"plot_peak_fdr.tsv"))
totals <- fread(file.path(difference,"plot_crossing_counts.tsv"))
counts <- fread(file.path(difference,"plot_peak_tallies.tsv"))
ref <- d[analysis=="exact" & (FDR_before<.05)!=(FDR_after<.05)]
id <- c("mark","method","design","chrom","workbook_start","end")
check <- audit_fields(ref,scatter[,names(ref),with=FALSE],id,"FDR")
stopifnot(all(check$changed==0L),all(check$changed_missing==0L),all(scatter$assay==scatter$mark),
          all((scatter$local=="Unchanged peak counts")==(scatter$extra_midpoints==0L)))
family <- c("mark","method","design")
actual <- models[analysis=="exact"]
results <- audit_fields(actual,counts[,names(actual),with=FALSE],family,"counts")
stopifnot(all(results$changed==0),all(results$changed_missing==0),
          all(counts$assay==counts$mark),all((counts$design=="genotype")==(counts$model=="Genotype only")))
points <- scatter[,.(events=.N,unchanged=sum(extra_midpoints==0L)),by=mark]
idx <- totals[points,on="mark",which=TRUE]
stopifnot(all(points$events==totals$events[idx]),all(points$unchanged==totals$unchanged[idx]),
          sum(counts$changed)==nrow(scatter),all(counts$changed==counts$FDR_crossings))
print(points)
cat(nrow(counts),"models and",nrow(scatter),"plotted changes recover the independent release checks.\n")
