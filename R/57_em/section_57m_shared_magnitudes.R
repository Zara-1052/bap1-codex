# 57_em/section_57m_shared_magnitudes.R
# How much of the shared pattern remains after removing the exact 8-mer?
# Unit: cross-sex product on one screen, then a mean across the four screens.
# Inputs: 57l signed products, chromosome omissions and individual sequence slopes.
# Outputs: 57_em/tables/shared.tsv.gz, shared_unavailable.tsv and components.tsv.
# Working directory: research/R
# Rscript 57_em/section_57m_shared_magnitudes.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/strand_moments.R")
records <- readRDS(file.path(em_tables,"shared_moments.rds"))
components <- read.delim(file.path(em_tables,"component_splits.tsv.gz"))
ratios <- c("rms_C","rms_M","rms_ratio","rms_delta","correlation","mutant_on_control",
            "drop_in_norm","delta_frac_ctr")
stopifnot(identical(names(records),age_screens))

# 1. The raw cross-sex product for a normal gain is in squared percentage
# points. For a magnitude in points take the root AFTER averaging the
# products. A negative product remains evidence about disagreement.
example <- lapply(records,"[[","gain primary T_minus raw")
print(do.call(rbind,lapply(example,function(z) z[1,])))
combined <- Reduce("+",example)/4
print(sqrt(combined[1,c("C","M","delta")]))
derive <- function(m) {
  ctrl <- m[,"C"]
  mut <- m[,"M"]
  shared <- m[,"shared"]
  d <- m[,"delta"]
  stopifnot(max(abs(d-m[,"delta_on_M"]+m[,"delta_on_C"]))<1e-8)
  if (min(ctrl)>0) m <- cbind(m,rms_C=sqrt(ctrl),mutant_on_control=shared/ctrl,delta_frac_ctr=d/ctrl)
  if (min(mut)>0) m <- cbind(m,rms_M=sqrt(mut))
  if (min(d)>0) m <- cbind(m,rms_delta=sqrt(d))
  if (min(ctrl,mut)>0) m <- cbind(m,rms_ratio=sqrt(mut/ctrl),
             correlation=shared/sqrt(ctrl*mut),drop_in_norm=sqrt(ctrl)-sqrt(mut))
  m
}

# 2. Ratios are defined only if the full denominator and all omitted
# denominators are positive. A missing batch result does not suppress a
# well-defined combined estimate. The chromosome intervals hold mice fixed.
keys <- names(records[[1]])
stopifnot(all(vapply(records,function(x) identical(names(x),keys),TRUE)))
summaries <- unavailable <- list()
for (key in keys) {
  parts <- strsplit(key," ",fixed=TRUE)[[1]]
  id <- data.frame(group=parts[1],coverage=parts[2],response=parts[3],component=parts[4])
  measurements <- lapply(records,"[[",key)
  total <- derive(Reduce("+",measurements)/4)
  summary <- genomic_interval(total)
  for (batch in 1:2) {
    chosen <- which(test_batch(names(measurements))==batch)
    single <- derive(Reduce("+",measurements[chosen])/2)
    summary[[paste0("batch",batch)]] <- single[1,match(summary$measure,colnames(single))]
  }
  lost <- setdiff(ratios,colnames(total))
  if (length(lost)) unavailable[[key]] <- data.frame(id,undefined=paste(sort(lost,method="radix"),collapse=","))
  summaries[[key]] <- data.frame(id,summary)
}
effects <- bind_rows(summaries)
missing <- bind_rows(unavailable)
print(effects %>% filter(group=="gain",coverage=="primary",response=="T_minus",
    component %in% c("raw","after_motif","after_adjusted"),measure %in% c("rms_C","rms_M","rms_ratio")))
print(head(missing))
write_precise(effects,file.path(em_tables,"shared.tsv.gz"))
write_precise(missing,file.path(em_tables,"shared_unavailable.tsv"))

# 3. For the additive and residual slope fits the individual male and
# female values supply a second interval. Average the two assignments
# that reuse each adult pair before computing that interval.
labels <- c("group","coverage","term","effect")
blocks <- c("estimate",paste0("omit",1:19))
fits <- split(components,do.call(paste,components[labels]))
slopes <- bind_rows(lapply(fits,function(z) {
  stopifnot(nrow(z)==4L,setequal(z$screen,as.integer(age_screens)))
  mean <- colMeans(z[blocks])
  genomic <- genomic_interval(matrix(mean,ncol=1L,dimnames=list(NULL,"slope")))
  paired <- rowsum(as.matrix(z[c("M","F")]),z$batch)/2
  values <- setNames(as.vector(t(paired)),c("M1","F1","M2","F2"))
  stopifnot(abs(base::mean(values)-genomic$value)<1e-9)
  half <- qt(.975,3)*sd(values)/2
  data.frame(z[1,labels],genomic[c("value","lo","hi")],pool_lo=genomic$value-half,
             pool_hi=genomic$value+half,t(values),row.names=NULL)
}))
print(subset(slopes,group=="gain" & coverage=="primary" & effect=="difference"))
write_precise(slopes,file.path(em_tables,"components.tsv"))
cat(nrow(effects),"product summaries,",nrow(missing),"with undefined measures,",
    nrow(slopes),"sequence contrasts in",em_tables,"\n")
