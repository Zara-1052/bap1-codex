# 29_parmar_method/section_29pm13_neighboring_samples.R
# Does a neighboring sample's first bin change the genotype calls?
# Unit    one adult peak or transcript under six versions of the tally
# Inputs  29pm05 output-format choices, 29pm09 factors and 29pm10 design
# Outputs sample-level leakage, differential calls, changed memberships and zero records
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm13_neighboring_samples.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_parmar_method/adult_comparisons.R")
dest <- file.path(out,"fits")
design <- readRDS(file.path(dest,"adult_design.rds"))
normalizers <- fread(file.path(out,"normalizers.tsv"))
versions <- readRDS(file.path(out,"format_variants.rds"))
regions <- fread(file.path(out,"eligibility.tsv.gz"))
depth <- normalizers$depth_factor
stopifnot(identical(rownames(design),normalizers$lib))

# 29pm13.1  How often does an added bin create a false observation? ----
# Rounding the total is different from adding rounded bins. Compare
# the historical overlapping tally with a nonoverlapping version of
# the same text or compressed matrix under each ordering assumption.
baseline <- c(scaled="scaled",compressed="scaled",compressed_overlap="compressed",
              text="scaled",text_grouped_overlap="text",text_alternating_overlap="text")
affected <- cells <- list()
for (name in names(versions)) {
  signal <- versions[[name]]
  reference <- versions[[baseline[[name]]]]
  changed <- which(signal!=reference & (signal==0 | reference==0),arr.ind=TRUE)
  if (nrow(changed)) cells[[name]] <- data.table(regions[changed[,1],.(set,row,identifier)],
    lib=colnames(signal)[changed[,2]],before=reference[changed],after=signal[changed])
  affected[[name]] <- rbindlist(lapply(unique(regions$set),function(panel) {
    r <- which(regions$set==panel & regions$keep)
    x <- signal[r,]
    y <- reference[r,]
    positive <- y>0
    relative <- abs((x-y)[positive]/y[positive])
    data.table(set=panel,variant=name,baseline=baseline[[name]],n=length(x),
      affected=sum(x!=y),added_signal=sum(y==0 & x>0),
      median_relative=median(relative),largest_relative=max(relative))
  }))
}
observations <- rbindlist(affected)
print(observations)
write_precise(observations,file.path(dest,"neighbor_effect.tsv"))
write_precise(rbindlist(cells,idcol="variant"),file.path(dest,"new_nonzero.tsv"))

# 29pm13.2  Refit on the original plots and after matching totals ----
# The review used all controls first when checking bin boundaries.
# The available genotype workflow alternates control and mutant. The
# Bap1 figure notebook is missing, so neither order is attributed to it.
fit_variants <- function(panel,multiplier) {
  lapply(versions,function(matrix) {
    x <- plot_matrix(matrix,regions,panel)
    values <- sweep(x,2L,multiplier,"*")
    adult_effect(values,design)
  })
}
all_counts <- changed_rows <- list()
for (panel in c("me3late","pcgenes")) {
  for (scale_name in c("percentile","depth")) {
    multiplier <- if (scale_name=="percentile") rep(1,length(depth)) else depth
    fits <- fit_variants(panel,multiplier)
    for (name in names(fits)) {
      historical <- fits[[name]]
      corrected <- fits[[baseline[[name]]]]
      stopifnot(identical(historical$region,corrected$region))
      delta <- data.table(region=historical$region,variant=name,panel=panel,scale=scale_name,
            historical=historical$decision,corrected=corrected$decision,
            historical_strong=historical$strong,corrected_strong=corrected$strong,
            ratio_before=historical$FC_ratio_of_means,ratio_after=corrected$FC_ratio_of_means,
            q_before=historical$adj.P.Val,q_after=corrected$adj.P.Val)
      i <- paste(panel,scale_name,name)
      changed_rows[[i]] <- delta[historical!=corrected | historical_strong!=corrected_strong]
      all_counts[[i]] <- delta[,.(n=.N,down=sum(historical=="down"),up=sum(historical=="up"),
          corrected_down=sum(corrected=="down"),corrected_up=sum(corrected=="up"),
          changed=sum(historical!=corrected),testable_changed=sum(is.na(q_before)!=is.na(q_after)),
          changed_1.5=sum(historical_strong!=corrected_strong),
          largest_q_change=max(abs(q_after-q_before),na.rm=TRUE),
          median_before=median(ratio_before,na.rm=TRUE),median_after=median(ratio_after,na.rm=TRUE)),
          by=.(variant,panel,scale)]
    }
  }
}
impact <- rbindlist(all_counts)
changes <- rbindlist(changed_rows)
print(impact[,.(variant,panel,scale,down,up,changed,testable_changed,changed_1.5)])
print(head(changes[order(-abs(q_before-q_after))]))
write_precise(impact,file.path(dest,"tally_effect.tsv"))
write_precise(changes,file.path(dest,"tally_changes.tsv.gz"))
cat("Saved separate overlap and precision consequences in",dest,"\n")
