# 29_normal_reference/section_29no08_library_effects.R
# Do the adult genotype differences consistently oppose normal H3K27me1 changes?
# Unit    a genotype difference of eight sample-specific projected slopes
# Inputs  29no05 H3K27me1 sample details and 29no07 full and omitted fits
# Outputs 29_normal_reference/tables/ normal_course effects, unsupported comparisons, individual slopes and library design
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no08_library_effects.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_projection.R")
out <- normal_root
models <- readRDS(file.path(out,"projected_slopes.rds"))
samples <- fread(file.path(out,"normal_course_sources.tsv"))[mark=="me1"]

# 29no08.1  Identify the independent experimental units ----
# The slope estimates come from the same set of regions. To
# compare genotypes, fit a model across the eight Bap1 samples.
# Collection and the estimable sex term leave four residual df.
design <- library_design(samples)
print(design)
write_precise(cbind(sample=samples$key,as.data.table(design)),file.path(out,"library_design.tsv"))
example <- models[[which(vapply(models,function(z)
          z$key$population=="sites" && z$key$mode=="density" && z$key$assignment=="ordered",TRUE))]]
v <- example$values$none$observed$age
print(cbind(samples,age_slope=v))
print(reference_fit(v,samples)$row)

# 29no08.2  Keep the two types of uncertainty separate ----
# The model interval reflects variation among adult libraries.
# A jackknife interval asks how much the slope changes if one
# autosome is left out. The same samples appear in every fit.
effects <- coefficients <- failures <- list()
for (model in models) {
  for (procedure in c("observed","cross")) for (field in age_terms) {
    stamp <- cbind(model$key,method=procedure,term=field)
    slopes <- lapply(model$values,function(z)z[[procedure]][[field]])
    missing <- names(slopes)[vapply(slopes,is.null,TRUE)]
    if (length(missing)) {
      failures[[length(failures)+1L]] <- cbind(stamp,unsupported=paste(missing,collapse=","))
      next
    }
    value <- slopes$none
    stopifnot(identical(names(value),samples$key))
    fit <- reference_fit(value,samples)$row
    omitted <- vapply(slopes[chromosome_order],genotype_shift,0)
    k <- length(omitted)
    half <- qt(.975,k-1)*sqrt((k-1)/k*sum((omitted-mean(omitted))^2))
    fit[,chr_low:=estimate-half]
    fit[,chr_high:=estimate+half]
    fit[,min_omission:=min(omitted)]
    fit[,max_omission:=max(omitted)]
    fit[,P63:=mean(value[5:6]-value[1:2])]
    fit[,P78:=mean(value[7:8]-value[3:4])]
    stopifnot(abs(fit$estimate-genotype_shift(value))<1e-10)
    effects[[length(effects)+1L]] <- cbind(stamp,fit)
    coefficients[[length(coefficients)+1L]] <- cbind(stamp,
                   samples[,.(sample=key,condition,collection,sex)],coefficient=unname(value))
  }
}
results <- rbindlist(effects)
unsupported <- rbindlist(failures)
if (!nrow(unsupported))
  unsupported <- data.table(population=character(),mode=character(),assignment=character(),
                   method=character(),term=character(),unsupported=character())
stopifnot(nrow(results)+nrow(unsupported)==length(models)*6L)
print(results[population %in% c("sites","long") & assignment=="ordered" & mode=="density" &
     term!="adult_at_fixed_age",.(population,method,term,estimate,low,high,chr_low,chr_high,P63,P78)])
write_precise(results,file.path(out,"normal_course_effects.tsv"))
write_precise(rbindlist(coefficients),file.path(out,"normal_course_samples.tsv.gz"))
write_precise(unsupported,file.path(out,"normal_course_unsupported.tsv"))
cat("Saved",nrow(results),"effects with",nrow(unsupported),"unsupported projections in",out,"\n")
