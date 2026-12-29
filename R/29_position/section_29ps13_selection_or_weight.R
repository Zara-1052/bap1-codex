# 29_position/section_29ps13_selection_or_weight.R
# Does selecting different positions or reweighting genes account for the change after ranking?
# Unit    a within-library difference between the two selection rules, with paired chromosome resampling
# Inputs  29ps12 matched pair choices, 29ps11 original totals and individual H3K27me3 counts
# Outputs 29_position/tables/exposure/ position_components sample effects, age interactions and numerical identity checks
# From research/R in mariner_env run
# Rscript 29_position/section_29ps13_selection_or_weight.R

library(data.table)
setDTthreads(1L)
source("29_position/change_components.R")
out <- scale_root
pairs <- readRDS(file.path(out,"pair_changes.rds"))
previous <- fread(file.path(out,"position_scales_estimates.tsv"),dec=".")
data <- position_data("initial")
blocks <- data$blocks
counts <- age_counts(data)
draws <- readRDS(file.path(position_root,"chromosome_draws.rds"))
reference <- c("estimate","low","high","chr_low","chr_high")
fits <- records <- samples <- identities <- list()

# 29ps13.1  Cross the two sets of positions with both mass vectors ----
# Hold the age and original library fixed. The complete
# change is the new weighted share minus the old weighted
# share. Check selection plus weight in all 3,000 draws.
for (method in names(pairs)) {
  q <- pairs[[method]]
  old_h <- match(q$old_high,blocks$block)
  old_l <- match(q$old_low,blocks$block)
  h <- match(q$high,blocks$block)
  l <- match(q$low,blocks$block)
  for (i in list(old_h,old_l,h,l)) stopifnot(identical(blocks$id[i],q$id))
  chrom <- blocks$chrom[old_h]
  same <- q$choice=="same"
  for (age in age_names) {
    meta <- data$samples[[age]]
    old <- count_fraction(counts[[age]],blocks$bp,old_h,old_l)
    new <- count_fraction(counts[[age]],blocks$bp,h,l)
    for (statistic in c("share","ordering")) {
      field <- if (statistic=="share") "share" else "order"
      result <- compare_positions(q$before,q$after,old[[field]],new[[field]],chrom,draws,same)
      difference <- result$difference
      select <- result$selection_contribution
      weight <- result$weight_contribution
      identities[[length(identities)+1L]] <- data.table(method,age,statistic,
           sample_gap=max(abs(difference$value-select$value-weight$value)),
           resampling_gap=max(abs(difference$boot-select$boot-weight$boot)))
      for (part in names(result)) {
        x <- result[[part]]
        fit <- reference_fit(x$value,meta,x$boot)
        id <- data.table(method,part,statistic,age)
        records[[length(records)+1L]] <- cbind(id,fit$row)
        samples[[length(samples)+1L]] <- cbind(meta[,.(key,collection,sex,condition)],level=x$value,id)
        name <- paste(method,part,statistic)
        fits[[name]][[age]] <- fit
        fits[[name]]$key <- id[,.(method,part,statistic)]
        if (part %in% c("usual","alternative","difference")) {
          comparison_name <- if (part=="difference") "minus_usual" else "absolute"
          label <- if (part=="usual") "usual" else method
          term <- previous[method==label & comparison==comparison_name &
                    statistic==id$statistic & age==id$age,..reference]
          stopifnot(nrow(term)==1L,max(abs(as.matrix(fit$row[,..reference])-as.matrix(term)))<1e-8)
        }
      }
    }
  }
}

# 29ps13.2  Compare methods within age, then adult minus early ----
# Each age uses different animals. The two age-specific
# chromosome distributions are subtracted draw by draw.
for (fit in fits) {
  combined <- reference_age(fit$early,fit$adult)
  records[[length(records)+1L]] <- cbind(fit$key,age="adult_minus_early",combined)
}
effects <- rbindlist(records,use.names=TRUE)
print(effects[statistic=="share" & age=="adult" &
    part %in% c("difference","selection_contribution","weight_contribution"),
    .(method,part,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"position_components_summary.tsv"))
write_precise(rbindlist(samples),file.path(out,"position_components_samples.tsv.gz"))
write_precise(rbindlist(identities),file.path(out,"position_decomposition_check.tsv"))
cat("Saved",nrow(effects),"effects and component estimates in",out,"\n")
