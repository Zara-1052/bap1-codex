# 29_position/section_29ps15_spacing_effects.R
# Which part of the ranking choice changes the H3K27me3 effect most?
# Unit    a prespecified contrast among five K36 scoring and baseline choices
# Inputs  29ps14 selected pairs, 29c12–15 block profiles and the 29ps11 share and order definitions
# Outputs 29_position/tables/exposure/ position_spacing estimates, individual levels, contrast coefficients and paired checks
# From research/R in mariner_env run
# Rscript 29_position/section_29ps15_spacing_effects.R

library(data.table)
setDTthreads(1L)
source("29_position/spacing.R")
source("29_visibility/reference_models.R")
out <- scale_root
d <- readRDS(file.path(out,"spacing_pairs.rds"))
data <- position_data("initial")
counts <- age_counts(data)
stopifnot(uniqueN(d$id)==1448L,uniqueN(d$split)==36L,uniqueN(d$rule)==5L)

# 29ps15.1  Preserve the shared chromosomes and sample identities ----
# The direct high-side share uses retained widths. The order
# score counts a tie as one half regardless of signal size.
# Compute all five versions on the same retained genes.
values <- setNames(lapply(spacing_rules,function(label)
         measure_extremes(d[rule==label],data,counts)),spacing_rules)
stopifnot(all(vapply(values,function(x)identical(x$genes$id,values$usual$genes$id),TRUE)))
print(spacing_terms)
write_precise(cbind(part=rownames(spacing_terms),as.data.table(spacing_terms)),
              file.path(out,"spacing_contrasts.tsv"))

# 29ps15.2  Contrast the five estimates before fitting the genotype term ----
# For each age keep the original collection and estimable sex
# covariates. The same linear contrast applies to each library
# and to the 3,000 paired chromosome resamples.
effects <- samples <- list()
for (metric in c("share","ordering")) {
  for (part in rownames(spacing_terms)) {
    coefficients <- spacing_terms[part,]
    fits <- list()
    for (age in age_names) {
      s <- data$samples[[age]]
      matched <- lapply(values,function(z)z$assays[[metric]][[age]])
      levels <- do.call(rbind,lapply(matched,"[[","samples"))
      genome <- do.call(rbind,lapply(matched,"[[","genome"))
      stopifnot(identical(dim(genome),c(5L,3000L)),identical(rownames(levels),names(coefficients)))
      y <- as.numeric(crossprod(coefficients,levels))
      b <- as.numeric(crossprod(coefficients,genome))
      fit <- reference_fit(y,s)
      ci <- probability_limits(b)
      fit$genome <- b
      fit$row[,c("chr_low","chr_high"):=list(ci[1L],ci[2L])]
      fits[[age]] <- fit
      id <- data.table(part,metric,age)
      effects[[length(effects)+1L]] <- cbind(id,fit$row)
      samples[[length(samples)+1L]] <- cbind(id,s[,.(sample=key,condition,collection,sex)],level=y)
    }
    estimates <- reference_age(fits$early,fits$adult)
    effects[[length(effects)+1L]] <- cbind(part=part,metric=metric,age="adult_minus_early",estimates)
  }
}

# 29ps15.3  Check the two ways to obtain the total change ----
# Adding the spacing and standardization contributions gets
# from usual to rank at the same baseline scale. Changing the
# control scale recovers the full difference from usual.
results <- rbindlist(effects,fill=TRUE)
audit <- results[,{
   x <- setNames(estimate,part)
   list(total=x["total"],difference=x["rank_baseline"]-x["usual"],
               sum_parts=sum(x[c("spacing","standardization","control_scale")]))
},by=.(metric,age)]
stopifnot(max(abs(audit$total-audit$difference))<1e-10,max(abs(audit$total-audit$sum_parts))<1e-10)
print(results[metric=="share" & age %in% c("adult","adult_minus_early") &
       part %in% c("usual","rank_baseline","total","spacing","standardization","control_scale"),
       .(age,part,estimate,low,high,chr_low,chr_high)])
write_precise(results,file.path(out,"position_spacing_effects.tsv"))
write_precise(rbindlist(samples),file.path(out,"position_spacing_samples.tsv.gz"))
write_precise(audit,file.path(out,"spacing_identity.tsv"))
cat("Saved",nrow(results),"component effects in",out,"\n")
