# 94_scale_review/section_94n04_trimmed_pairs.R
# Do paired library comparisons support the same reference as all-library RLE?
# Unit    A same-date mutant/control pair over bins where both have a midpoint.
# Inputs  94n01 eligibility, 94n02 counts, 94n03 library factors.
# Outputs 94_scale_review/tables/{trimmed_pairs.tsv,trimmed_bins.rds,
#         tie_checks.tsv}.
# From research/R in mariner_env run
# Rscript 94_scale_review/section_94n04_trimmed_pairs.R

source("94_scale_review/scale_inputs.R")
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)
reference <- readRDS(file.path(tables,"reference_bins.rds"))
counts <- readRDS(file.path(tables,"fragment_bins.rds"))
metadata <- read_scale("libraries.tsv")
dates <- sort(unique(metadata$collection_date))
m_trim <- .30
a_trim <- .05

# 1. Compare reads as a fraction of each library's eligible depth.
# M is a log ratio of shares. A is the average log share. Use inclusive
# limits for ties. Keep the historical binary64 logarithm for exact ties
# and check the native R operation as a second arithmetic path.
trimmed <- function(observed,control,logarithm=log2) {
  keep <- observed>0L & control>0L
  o <- observed[keep]/sum(observed)
  r <- control[keep]/sum(control)
  m <- logarithm(o/r)
  a <- .5*logarithm(o*r)
  limit_m <- quantile(m,c(m_trim,1-m_trim),names=FALSE,type=7)
  limit_a <- quantile(a,c(a_trim,1-a_trim),names=FALSE,type=7)
  selected <- m>=limit_m[1] & m<=limit_m[2] & a>=limit_a[1] & a<=limit_a[2]
  if (!any(selected)) stop("No supported comparison after trimming")
  summary <- data.frame(positive=sum(keep),selected=sum(selected),
        lo_m=limit_m[1],hi_m=limit_m[2],lo_a=limit_a[1],hi_a=limit_a[2],
        factor=mean(m[selected]))
  list(summary=summary,keep=keep,selected=selected,m=m,a=a)
}
original_log <- function(x) array_from_file(np$log2(x))
x <- counts[["15000"]][reference[["15000"]]$index,]
first <- trimmed(x[,"H2AK119ubLateMut1"],x[,"H2AK119ubLateCtrl1"],original_log)
print(first$summary)
print(head(data.frame(bin=reference[["15000"]]$index[first$keep],
         log_ratio=first$m,average=first$a,selected=first$selected)))

# 2. Cross every mutant with every control collected on its date.
# The method uses an unweighted mean over retained bins. This differs
# from a package TMM fit with precision weights and a chosen reference.
pairs <- profiles <- ties <- list()
for (width in widths) {
  id <- as.character(width)
  x <- counts[[id]][reference[[id]]$index,,drop=FALSE]
  for (date in dates) {
    on_date <- metadata[metadata$collection_date==date,]
    cases <- on_date$public_name[on_date$genotype=="mut"]
    controls <- on_date$public_name[on_date$genotype=="ctrl"]
    for (mut in cases) for (ctrl in controls) {
      index <- length(profiles)+1L
      fit <- if (index==1L) first else trimmed(x[,mut],x[,ctrl],original_log)
      native <- trimmed(x[,mut],x[,ctrl])
      stopifnot(identical(fit$keep,native$keep))
      profiles[[index]] <- fit
      pairs[[index]] <- data.frame(index,width,date,mut,ctrl,fit$summary)
      limits <- fit$summary
      ties[[index]] <- data.frame(index,width,date,mut,ctrl,
          on_m=sum(fit$m %in% c(limits$lo_m,limits$hi_m)),
          on_a=sum(fit$a %in% c(limits$lo_a,limits$hi_a)),
          native_changed=sum(fit$selected!=native$selected),
          native_factor=native$summary$factor,difference=native$summary$factor-limits$factor)
    }
  }
}
pair_table <- do.call(rbind,pairs)
rounding <- do.call(rbind,ties)
print(pair_table)
print(rounding)
saveRDS(profiles,file.path(tables,"trimmed_bins.rds"))
save_scale(pair_table,"trimmed_pairs.tsv")
save_scale(rounding,"tie_checks.tsv")
cat("Saved",nrow(pair_table),"within-date library comparisons in",tables,"\n")
