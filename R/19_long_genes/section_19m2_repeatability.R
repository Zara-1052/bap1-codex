# 19_long_genes/section_19m2_repeatability.R
# Does the intron-versus-junction difference survive adjustment for measurement noise?
# Unit    One unselected gene with within-assay repeated estimates
# Inputs  19m per-gene contrasts and raw counts
# Outputs 19_long_genes/tables/component_{support,effects,eligibility,chromosome_omissions}
# From research/R in cleave run   Rscript 19_long_genes/section_19m2_repeatability.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/regions.R")
source("19_long_genes/component_statistics.R")
out <- "19_long_genes/tables"
data <- readRDS(file.path(out,"component_genes_unrounded.rds"))
measurements <- readRDS(file.path(out,"component_inputs.rds"))
settings <- data.frame(variant = c(rep("main",3),"universal","plain","no_mask"),cut = c(10,25,50,10,10,10))
adjustment <- list(none = character(),abundance = basic,normal = c(basic,external),
                   average_state = c(basic,external,extra))
groups <- c(rna_sources,targets)
columns <- c("method","outcome","measure")

# 19m2.1  Compare correlations, conditional associations and repeat signals
# With distinct libraries the off-diagonal covariance estimates repeatable
# signal under a common-effect model. A nonpositive estimate cannot support
# division by its square root. Preserve these absences through every omission.
example <- data$panel == "other" & data$measured_all
x <- measurements$response$intron[example, ]
print(round(cov(x),3))
print(repeat_signal(x))

# Refit each projection after omitting one chromosome. Holding coefficients
# fixed would ignore variation in the covariate fit across omitted genes.
jackknife <- function(d,values,terms) {
  model <- as.matrix(d[terms])
  calculate <- function(keep) {
    observed <- lapply(values,function(x) x[keep, ,drop = FALSE])
    component_association(observed,model[keep, ,drop = FALSE])
  }
  point <- calculate(rep(TRUE,nrow(d)))
  omitted <- vapply(autosomes,function(chr) {
    reduced <- calculate(d$chrom != chr)
    aligned <- left_join(point[columns],reduced,by = columns,relationship = "one-to-one")
    stopifnot(all(!is.na(aligned$value) | aligned$method == "scaled_covariance"))
    aligned$value
  },numeric(nrow(point)))
  width <- qt(.975,18)*sqrt(18*rowMeans((omitted-rowMeans(omitted))^2))
  summary <- data.frame(point,n = nrow(d),lo = point$value-width,hi = point$value+width,
                        minimum = apply(omitted,1,min),maximum = apply(omitted,1,max))
  list(summary = summary,omissions = data.frame(point[columns],omitted))
}

# 19m2.2  The support criterion acts on each raw RNA measurement
# The main abundance covariates remain the original ones in the alternate
# splice-junction and unclipped-pair comparisons. The historical no_mask
# label means removing all genes touching the general blacklist.
models <- support <- membership <- omissions <- list()
for (i in seq_len(nrow(settings))) {
  variant <- settings$variant[i]
  threshold <- settings$cut[i]
  keys <- groups
  if (variant == "universal") keys[2] <- "universal"
  if (variant == "plain") keys[1] <- "plain"
  valid <- Reduce("&",lapply(measurements$raw[keys[1:4]],function(x) {
    complete.cases(x) & rowMeans(x) >= threshold
  }))
  if (variant == "no_mask") valid <- valid & !data$artifact
  outside <- valid & data$panel == "other"
  for (name in names(adjustment)) {
    terms <- adjustment[[name]]
    keep <- outside
    if (length(terms)) keep <- keep & complete.cases(data[terms])
    stopifnot(setequal(autosomes,data$chrom[keep]))
    header <- data.frame(specification = variant,read_cut = threshold,control = name)
    values <- lapply(measurements$response[keys],function(x) x[keep, ,drop = FALSE])
    names(values) <- groups
    result <- jackknife(data[keep, ],values,terms)
    models[[length(models)+1L]] <- data.frame(header,result$summary)
    omissions[[length(omissions)+1L]] <- data.frame(header,result$omissions)
    support[[length(support)+1L]] <- data.frame(header,genes = nrow(data),threshold = sum(valid),
                                                outside = sum(outside),n = sum(keep))
    membership[[length(membership)+1L]] <- data.frame(header,gid = data$gid,valid,outside,keep)
    cat(variant,threshold,name,sum(keep),"genes\n")
  }
}
estimates <- bind_rows(models)
print(filter(estimates,outcome == "share",specification == "main",read_cut == 10,
             measure == "intron_minus_junction") %>% select(control,method,n,value,lo,hi))
write_long(bind_rows(support),file.path(out,"component_support.tsv"))
write_long(estimates,file.path(out,"component_effects.tsv.gz"),digits = 10L)
write_long(bind_rows(omissions),file.path(out,"component_chromosome_omissions.tsv.gz"))
write_long(bind_rows(membership),file.path(out,"component_eligibility.tsv.gz"))
