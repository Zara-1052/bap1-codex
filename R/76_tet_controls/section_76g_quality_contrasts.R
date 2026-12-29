# 76_tet_controls/section_76g_quality_contrasts.R
# How much of the quality sensitivity comes from changing the set of sites?
# Unit: a raw TKO minus WT contrast under a stated dyad selection.
# Inputs: 76f chromosome summaries, 72a common chromosome draws.
# Outputs: 76_tet_controls/tables/quality_support.tsv.gz and quality_impact.tsv
# Working directory: research/R
# Rscript 76_tet_controls/section_76g_quality_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("76_tet_controls/technical_effects.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
sums <- data.table::fread(file.path(control_tables,"quality_support_by_chrom.tsv.gz"),
                          na.strings="NA",data.table=FALSE)
keys <- c("mode","support","selection","weight","group")
draws <- rbind(observed=rep(1,19L),pc_draws())
minimum <- 15L

# 1. A quality rule can remove observations or change the measured
# fraction. For a given support keep all the estimators available on
# its observed chromosomes. Resample those chromosome totals together.
quality_draws <- function(x) {
  j <- match(x$chrom,chromosomes)
  stopifnot(!anyDuplicated(j),!anyNA(j))
  feature <- setdiff(names(x),c(keys,"window","n","elements","chrom"))
  use <- feature[colSums(!is.na(x[feature]))>0]
  matrix <- matrix(0,19L,length(use),dimnames=list(chromosomes,use))
  matrix[j, ] <- as.matrix(x[use])
  stopifnot(!anyNA(matrix))
  n <- numeric(19L)
  n[j] <- if (x$weight[1]=="site") x$n else x$elements
  den <- drop(draws %*% n)
  values <- 100*(draws %*% matrix)/ifelse(den>0,den,NA_real_)
  list(values=values,n=sum(x$n),regions=sum(x$elements),blocks=sum(n>0))
}

# 2. In the retained analysis the coordinates are fixed to those
# surviving Q20. Subtract processing choices within the same draw.
# This can differ from subtracting estimates from separate populations.
original <- sums %>% filter(mode=="r1_or_r2",group=="pc_late",selection=="retained",
                             weight=="region",support=="six")
example <- add_spatial(lapply(split(original,original$window),quality_draws))
print(technical_intervals(example$spatial) %>% filter(signal %in% c("q20_h","all_h","all_minus_q20")))

# 3. Repeat for matched late-read choices, separate mates, WT
# pooling and the wider support available without the initial filter.
rows <- list()
for (part in split(sums,sums[keys],drop=TRUE)) {
  labels <- as.list(part[1,keys])
  windows <- add_spatial(lapply(split(part,part$window),quality_draws))
  for (name in names(windows)) {
    sample <- windows[[name]]
    if (sample$regions<minimum) next
    key <- paste(c(unlist(labels),name),collapse=" ")
    rows[[key]] <- data.frame(labels,window=name,technical_intervals(sample))
  }
}
estimates <- bind_rows(rows)
focus <- estimates %>% filter(mode=="r1_or_r2",group=="pc_late",window=="spatial",
        weight=="region",support=="six",signal %in% c("q20_h","all_h","late_h","late_q20_h","all_minus_q20"))
print(focus[c("selection","regions","signal","estimate","lo","hi")])
write_precise(focus,file.path(control_tables,"quality_impact.tsv"))
write_precise(estimates,file.path(control_tables,"quality_support.tsv.gz"))
cat(nrow(estimates),"quality comparisons saved under",control_tables,"\n")
