# 59_cerebellar_dnmt/filter_effects.R
# Reassemble the full raw-read comparison only from per-call data.
# A raw filter class of 3 marks a consecutive run, even if conflicting
# mates would have resolved a base differently in the final CG call.
source("59_cerebellar_dnmt/filter_regions.R")
read_raw_result <- function(file) {
  data.table::fread(file,sep="\t",na.strings="NA",nThread=1L,data.table=FALSE)
}
# Omit the same chromosome across all libraries, protocols and
# age assignments. Reuse the sparse study's mean and regression rules.
effects_under_filter <- function(runs,label) {
  tags <- values <- coverage <- list()
  for (j in seq_along(runs)) {
    by_chromosome <- lapply(runs[[j]],function(d) d[[label]]$summaries)
    stopifnot(identical(names(by_chromosome),autosomes))
    for (key in names(by_chromosome[[1]])) {
      terms <- strsplit(key," ",fixed=TRUE)[[1]]
      mode <- terms[1]
      meta <- data.frame(mode,group=terms[2],sample=dnmt_names[j],screen=terms[3])
      stats <- combine_dnmt(lapply(by_chromosome,"[[",key))
      estimate <- sparse_coefficients(stats,mode)
      i <- length(tags)+1L
      tags[[i]] <- meta
      coverage[[i]] <- data.frame(filter=label,meta,as.data.frame(estimate$support),row.names=NULL)
      values[[i]] <- estimate$values[intersect(names(estimate$values),filter_metrics)]
    }
  }
  complete <- four_screens(list(labels=dplyr::bind_rows(tags),values=values))
  list(support=dplyr::bind_rows(coverage),estimates=equal_libraries(complete))
}
# Keep group definitions and uncertainty paired when comparing
# a stricter rule against retaining all observed CG calls.
raw_report <- function(runs) {
  rows <- support <- list()
  tag <- function(z) do.call(paste,z[dnmt_keys])
  for (label in names(cutoffs)) {
    collected <- effects_under_filter(runs,label)
    support[[label]] <- collected$support
    current <- collected$estimates
    rows[[label]] <- data.frame(filter=label,sparse_intervals(current)$summary)
    if (label=="none") {
      baseline <- current
    } else {
      j <- match(tag(current$keys),tag(baseline$keys))
      if (anyNA(j)) {print(head(current$keys[is.na(j),]));stop("No unfiltered comparison")}
      difference <- current
      difference$values <- current$values-baseline$values[j,,drop=FALSE]
      name <- paste0(label,"_minus_none")
      rows[[name]] <- data.frame(filter=name,sparse_intervals(difference)$summary)
    }
  }
  list(support=dplyr::bind_rows(support),effects=dplyr::bind_rows(rows))
}
# The bound uses all unfiltered dyads in the denominator, including
# partially changed dyads whose rate can still move after filtering.
filter_totals <- function(runs) {
  gather <- function(field) dplyr::bind_rows(lapply(runs,function(s) dplyr::bind_rows(lapply(s,function(d)
                         dplyr::bind_rows(lapply(d,"[[",field))))))
  removed <- gather("removed")
  by <- c("filter","group","screen","sample")
  impact <- aggregate(removed[setdiff(names(removed),by)],removed[by],sum)
  impact$bound_pp <- 100*impact$touched/impact$starting_dyads
  overlap <- gather("overlap")
  by <- c("sample","filter")
  pooled <- aggregate(overlap[setdiff(names(overlap),by)],overlap[by],sum)
  pooled$agreement <- pooled$agree/pooled$unit_both
  list(impact=impact,overlap=pooled)
}
