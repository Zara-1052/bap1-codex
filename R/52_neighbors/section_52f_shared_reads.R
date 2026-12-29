# 52_neighbors/section_52f_shared_reads.R
# Does removing shared counting noise agree with an independent
# cross-batch calculation? Unit: a genomic region with common support.
# Inputs: 52e chromosome sums and 51a adult pool identities.
# Outputs: 52_neighbors/tables/{site_results.tsv,site_pools.tsv.gz,
# site_omissions.rds}. Working directory: research/R
# Rscript 52_neighbors/section_52f_shared_reads.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("shared/precision.R")
tables <- "52_neighbors/tables"
summaries <- readRDS(file.path(tables,"site_by_chr.rds"))
adult <- filter(pools,stage=="adult")
marks <- c("M","H","S","Z","N","read_M","read_H","read_S")
products <- c("shared","cross","distinct","corrected","counterterm","old_shared","old_cross","old_M","old_H")

# 1. Sum numerators across autosomes before dividing by the number
# of supported regions. Keep the mean of site percentages distinct
# from the count-weighted mean within a region.
estimate <- function(x) {
  x <- x[match(autosomes,x$chrom),]
  stopifnot(identical(x$chrom,autosomes))
  n <- omit_sum(x$n)
  key <- data.frame(x[1,c("panel","window","support")],n=n[1],sites=sum(x$sites))
  by_panel <- function(field) omit_sum(x[[field]])/n
  measures <- observed <- list()
  for (mark in marks) {
    levels <- vapply(paste0(mark,0:7),by_panel,numeric(20))
    measures[[mark]] <- rowMeans(levels[,5:8]-levels[,1:4])
    observed[[mark]] <- data.frame(key,mark,sample_id=adult$sample_id,value=levels[1,],row.names=NULL)
  }

  # 2. The correction uses the known covariance term at n>=2.
  # The disjoint product uses separate pool measurements. Agreement
  # would support sampling variation as an explanation for the gap.
  for (metric in products) {
    values <- by_panel(metric)
    if (anyNA(values)) {
      stopifnot(all(is.na(values)),metric %in% c("old_shared","old_cross","old_M","old_H",
                                              "counterterm","corrected"))
    } else measures[[metric]] <- values
  }
  if (!is.null(measures$corrected)) {
    stopifnot(max(abs(measures$corrected-measures$shared-measures$counterterm))<1e-5)
    measures$corrected_minus_cross <- measures$corrected-measures$cross
  }
  # 3. Compare opposing state products on the same set of dyads.
  # All-modified S now includes untyped Z. Check the typed alternative.
  measures$log_HM <- log2(by_panel("HM")/by_panel("MH"))
  measures$log_SU <- log2(by_panel("SU")/by_panel("US"))
  measures$excluded_untyped <- measures$M+measures$H
  stopifnot(max(abs(measures$S-measures$Z-measures$excluded_untyped))<1e-5)
  rows <- lapply(names(measures),function(metric)
    data.frame(key,metric,genomic_interval(measures[[metric]])))
  list(results=bind_rows(rows),libraries=bind_rows(observed),omissions=measures)
}
ub <- filter(summaries,panel=="ub_gain",window=="core",support=="min2")
example <- estimate(ub)
print(example$results)
print(filter(example$libraries,mark=="H"))

# 4. Repeat at all depths, including the historical intersection
# and the balanced choice of minimum 5, maximum 60 and ratio <=3.
groups <- group_split(group_by(summaries,panel,window,support))
records <- lapply(groups,estimate)
names(records) <- vapply(groups,function(x) paste(x$panel[1],x$window[1],x$support[1]),"")
results <- bind_rows(lapply(records,"[[","results"))
libraries <- bind_rows(lapply(records,"[[","libraries"))
print(results %>% filter(support=="min2",window!="flank",
       metric %in% c("shared","cross","corrected","corrected_minus_cross")) %>%
       dplyr::select(panel,n,metric,value) %>% tidyr::pivot_wider(names_from=metric,values_from=value))
saveRDS(lapply(records,"[[","omissions"),file.path(tables,"site_omissions.rds"))
write_precise(results,file.path(tables,"site_results.tsv"),10)
write_precise(libraries,file.path(tables,"site_pools.tsv.gz"),10)
cat("Saved",nrow(results),"effects and",nrow(libraries),"library measurements in",tables,"\n")
