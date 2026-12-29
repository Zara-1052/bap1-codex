# 77_matched_histories/section_77b_two_histories.R
# Is one region class more TKO-sensitive at the same P7 background?
# Unit: an event within a history, window, chromosome, stratum and assay.
# Inputs: 74b binned coverage and C counts, 74c contrasts and 72a chromosome draws.
# Outputs: 77_matched_histories/tables/{history_balance,history_support,pc_weights}.tsv.gz
# and eligibility.tsv
# Working directory: research/R
# Rscript 77_matched_histories/section_77b_two_histories.R

suppressPackageStartupMessages(library(dplyr))
source("77_matched_histories/shared_weights.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
dir.create(history_tables,recursive=TRUE,showWarnings=FALSE)
bins <- direct_sums("bins")
comparisons <- read.delim(file.path(direct_tables,"comparison_groups.tsv"))
draws <- rbind(observed=rep(1,19L),pc_draws())
minimum <- 50

# 1. Balance sites open late and early on the same distribution
# of pre-TKO P7 state and density. A bin present only in the late
# group or only at centers cannot enter. All 24 columns must agree
# on the total weight for each shared bin.
late_early <- c("pc_late","pc_early")
parts <- c("core","flank")
r1 <- filter(bins,mode=="r1",group %in% late_early)
measured <- channel_grid(r1,late_early,parts)
matched <- common_weights(measured$n)
print(head(weight_table(matched,late_early,parts)))
print(data.frame(cell_labels(late_early,parts,pc_channels),n=matched$n,
                  kept=matched$used,effective=matched$effective))
total <- resample_sums(measured$n,matched$active,matched$pc,draws)
C <- resample_sums(measured$C,matched$active,matched$pc,draws)
effect <- history_change(100*C/total,"mean")
print(spatial_difference(effect$h)[1, ])

# 2. Keep individual windows and the within-draw spatial change.
# Gene contrasts use the same weighting rule over twelve columns.
# Subtract the second group from the first before taking quantiles.
signal_rows <- function(changes,groups,windows) {
  rows <- list()
  for (mark in names(changes)) {
    x <- changes[[mark]]
    values <- list()
    values[[windows[1]]] <- x[,1:2,drop=FALSE]
    if (length(windows)==2L) {
      values$flank <- x[,3:4,drop=FALSE]
      values$spatial <- values$core-values$flank
    }
    for (name in names(values)) {
      v <- values[[name]]
      estimates <- cbind(v,v[,1]-v[,2])
      limits <- chromosome_limits(estimates[-1, ])
      rows[[paste(name,mark)]] <- data.frame(window=name,term=c(groups,"difference"),mark,
                         value=estimates[1, ],lo=limits[,1],hi=limits[,2])
    }
  }
  bind_rows(rows)
}

# 3. Repeat across histories and the eight read policies.
# A P7 correction subtracts sampled expected counts as well as
# balancing their distribution. It does not rescale the count n.
out <- weights <- support <- selection <- list()
for (mode in direct_modes) {
  x <- bins[bins$mode==mode, ]
  for (i in seq_len(nrow(comparisons))) {
    groups <- c(comparisons$group[i],comparisons$subtract[i])
    windows <- if (any(x$group==groups[1] & x$window=="gene")) "gene" else c("core","flank")
    input <- channel_grid(x,groups,windows)
    fit <- common_weights(input$n)
    label <- list(mode=mode,late=groups[1],other=groups[2])
    key <- paste(mode,i)
    if (is.null(fit)) {
      selection[[key]] <- data.frame(label,strata=0L,min_eff=NA_real_,missing_draw=TRUE,eligible=FALSE)
      next
    }
    weights[[key]] <- data.frame(label,weight_table(fit,groups,windows))
    den <- resample_sums(input$n,fit$active,fit$pc,draws)
    meta <- c(label,list(strata=sum(fit$active),min_eff=min(fit$effective)))
    eligible <- min(fit$effective)>=minimum && all(den>0)
    selection[[key]] <- data.frame(meta,missing_draw=any(den<=0),eligible)
    if (!eligible) next
    cells <- cell_labels(groups,windows,pc_channels) %>% rename(channel=assay)
    support[[key]] <- data.frame(meta,cells,n=fit$n,n_used=fit$used,effective=fit$effective)
    for (adjust in c("none","p7")) {
      y <- if (adjust=="none") input$C else input$C-input$expected
      rates <- 100*resample_sums(y,fit$active,fit$pc,draws)/den
      for (control in c("WT1","WT2","mean")) {
        values <- history_change(rates,control)
        out[[paste(key,adjust,control)]] <- data.frame(meta,correction=adjust,control,
                                                  signal_rows(values,groups,windows))
      }
    }
  }
  cat(mode,nrow(comparisons),"paired group tests\n")
}
estimates <- bind_rows(out)
eligibility <- bind_rows(selection)
print(filter(eligibility,!eligible))
print(filter(estimates,mode=="r1",correction=="none",control=="mean",term=="difference",
             window %in% c("spatial","gene"),mark=="h"))
write_precise(estimates,file.path(history_tables,"history_balance.tsv.gz"))
write_precise(bind_rows(support),file.path(history_tables,"history_support.tsv.gz"))
write_precise(bind_rows(weights),file.path(history_tables,"pc_weights.tsv.gz"))
write_precise(eligibility,file.path(history_tables,"eligibility.tsv"))
cat(nrow(estimates),"balanced comparisons in",history_tables,"\n")
