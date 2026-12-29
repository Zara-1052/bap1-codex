# 27_esc/section_27u_unweighted_rates.R
# How different are the two tails before balancing? This calculation
# was specified for a larger study. Run it separately on the available
# EV pair data and label these results as a new sensitivity.
# Unit: one window selected by a K36me2 pair, no fitted weights.
# Inputs: 27f fixed windows, 27g counts and 27i scales.
# Outputs: tables/planned/ev_only distributions, associations and
# unadjusted direction rates. The wider profiles remain unmeasured.
# Working directory: research/R
# Rscript 27_esc/section_27u_unweighted_rates.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("27_esc/esc_assignments.R")
source("29_polycomb/event_rates.R")
phase <- Sys.getenv("BAP1_CONWAY_PHASE","ev")
out <- file.path("27_esc/tables/planned",if(phase=="ev") "ev_only" else phase)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
panel <- if (phase=="ev") esc_panel(phase=phase) else readRDS(file.path(out,"panel.rds"))
populations <- esc_choices(panel)
ranks <- esc_change(panel,"di")
select <- c("active_upper","active_all","intergenic_upper","intergenic_all","clean_all")
distributions <- rates <- associations <- chosen <- list()

# 27u.1  Select by one K36 pair, then inspect the opposite pair ----
# The set of windows here is determined by the first assay only.
# For two-pair marks a gain can have at least one supporting pair,
# but consistency requires both to have observed counts.
for (selection in select) {
  index <- which(populations[[selection]])
  sites <- panel$sites[index]
  for (j in 1:2) {
    score <- ranks[index,j]
    cuts <- quantile(score,c(.25,.75),names=FALSE)
    if (cuts[2L]<=cuts[1L]) stop("Inseparable score thresholds in ",selection)
    high <- score>=cuts[2L]
    low <- score<=cuts[1L]
    joint <- high | low
    stamp <- data.table(selection,split=j,total=length(index),left=cuts[1L],right=cuts[2L],n_both=sum(high & low))
    chosen[[paste(selection,j)]] <- cbind(selection,split=j,sites,score,checked=ranks[index,3L-j],upper=high,lower=low)
    draws <- chromosome_draws(sites$chrom[joint],551944L,10000L)
    for (comparison in panel$contrasts$contrast) {
      if (is.null(paired_rows(panel,comparison,"tri"))) next
      for (assay in c("tri","ub","di")) {
        matched <- paired_rows(panel,comparison,assay)
        if (is.null(matched)) next
        for (unit in c("cpm","rx")) {
          difference <- esc_change(panel,assay,comparison,unit)[index,,drop=FALSE]
          raw <- panel$counts[index,matched$first,drop=FALSE]+panel$counts[index,matched$second,drop=FALSE]
          if (assay=="di" && comparison=="EV") {
            difference <- difference[,3L-j,drop=FALSE]
            raw <- raw[,3L-j,drop=FALSE]
          }
          delta <- rowMeans(difference)
          coverage <- rowSums(raw)
          header <- cbind(stamp,contrast=comparison,mark=assay,scale=unit,n_pairs=ncol(difference))
          label <- paste(selection,j,comparison,assay,unit)
          associations[[label]] <- cbind(header,rho=cor(score,delta,method="spearman"),pearson=cor(score,delta))
          flags <- list(gain=delta>0,loss=delta<0,large_gain=delta>1,large_loss=delta< -1)
          if (ncol(difference)==2L) {
            flags$positive_both <- rowSums(difference>0 & raw>0)==2L
            flags$negative_both <- rowSums(difference<0 & raw>0)==2L
          }
          flags <- lapply(flags,function(hit)hit & coverage>0)
          for (name in c("higher_K36","lower_K36")) {
            pick <- if (name=="higher_K36") high else low
            distribution <- data.table(group=name,n=sum(pick),zero_pairs=sum(coverage[pick]==0),
               fewer_10=sum(coverage[pick]<10),n_zeros=sum(delta[pick]==0 & coverage[pick]>0),
               mean=mean(delta[pick]),median=median(delta[pick]),
               q10=quantile(delta[pick],.1),q90=quantile(delta[pick],.9))
            event_counts <- as.data.table(lapply(flags,function(event)sum(event[pick])))
            distributions[[paste(label,name)]] <- cbind(header,distribution,event_counts)
          }
          # 27u.2  Form a risk ratio for each H3K27me3 response flag ----
          # Omit bounds for a relative rate when either arm has no event.
          if (assay!="tri") next
          for (event in names(flags)) {
            response <- as.data.table(event_comparison(sites$chrom[joint],high[joint],
                              flags[[event]][joint],event,selection,draws))
            if (min(response$events_case,response$events_other)==0L)
              response[,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
            rates[[paste(label,event)]] <- cbind(header,response)
          }
        }
      }
    }
  }
}
summary <- rbindlist(distributions,fill=TRUE,use.names=TRUE)
print(summary[selection=="active_upper" & mark=="tri" & scale=="rx",.(split,group,n,fewer_10,mean,gain,loss)])
write_precise(summary,file.path(out,"distributions.tsv"))
write_precise(rbindlist(associations),file.path(out,"associations.tsv"))
write_precise(rbindlist(rates,use.names=TRUE),file.path(out,"rates.tsv"))
write_precise(rbindlist(chosen),file.path(out,"ordering.tsv.gz"))
cat("Unweighted comparison on",phase,"only. Saved",out,"\n")
