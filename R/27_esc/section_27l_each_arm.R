# 27_esc/section_27l_each_arm.R
# Can both matched H3K36 groups gain H3K27me3 even when their responses
# differ little? Does this depend on the denominator?
# Unit: one weighted group, ChIP pair and calibration. Separately count
# the proportion of individual windows supporting a change in direction.
# Inputs: 27i calibrated libraries, 27j pooled weights and 27k contrasts.
# Outputs: tables/arms group responses, event counts, chromosome draw
# multiplicities and per-site calls under two normalization conventions.
# Optional results after 27x1 go to tables/thirteen with BAP1_CONWAY_COVERAGE=13.
# Working directory: research/R
# Rscript 27_esc/section_27l_each_arm.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("27_esc/esc_effects.R")
source("29_polycomb/chromosome_draws.R")
# The reported series used 14 profiles. The 27x1 contingency has
# 13 measured profiles, of which 12 belong to complete pairs.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
metadata <- file.path(root, "calibration/ev_metadata.rds")
out <- file.path(root,"arms")
dir.create(out,showWarnings=FALSE)
panel <- esc_panel(metadata=metadata)
fits <- readRDS(file.path(root,"selection/conway_ev_50_all_averages.rds"))
effects <- fread(file.path(root,"effects/conway_ev_50_all_effects.tsv.gz"))
labels <- c("higher","lower")
targets <- c("active_upper","intergenic_upper")
design <- "local"
draws <- chromosome_draws(panel$sites$chrom)
saveRDS(draws,file.path(out,"chromosome_draws.rds"))

# 27l.1  A directional call requires an observation in every ChIP pair ----
# At least one of the two libraries in each comparison must have a count.
# A missing pair and a tie both fail the gain criterion but differ in
# what can be inferred. The sum of raw counts defines the depth flag.
pair <- paired_rows(panel,"EV","tri")
total <- panel$counts[,pair$first,drop=FALSE]+panel$counts[,pair$second,drop=FALSE]
useful <- rowSums(total>0L)==ncol(total)
events <- list()
for (scale in c("cpm","rx")) {
  changes <- esc_change(panel,"tri","EV",scale,.5)
  score <- rowMeans(changes)
  calls <- data.table(gain=score>0 & useful,loss=score<0 & useful,tie=score==0 & useful,
          missing_pair=!useful,below_ten_reads=rowSums(total)<10L,
          gain_all=rowSums(changes>0)==ncol(changes) & useful,
          loss_all=rowSums(changes<0)==ncol(changes) & useful,
          large_gain=score>1 & useful,large_loss=score< -1 & useful)
  stopifnot(all(rowSums(calls[,1:4])==1L))
  # In the contingency a single informative pair determines the call.
  # Keep the unavailable second-pair measurement missing in the export.
  second <- if (ncol(changes)==2L) changes[,2L] else NA_real_
  write_precise(cbind(panel$sites[,.(row,chrom,start,end)],pair1=changes[,1L],pair2=second,
                   average=score,calls),file.path(out,paste0(scale,"_events.tsv.gz")))
  events[[scale]] <- calls
}

# 27l.2  Recalculate the genotype effects within each arm ----
# Use the same two weight columns for all three scales. A calibrated
# gain in each arm and a zero high-minus-low effect are compatible.
summary <- responses <- estimates <- list()
for (subset in targets) {
  fit <- fits[[paste(subset,design)]]
  stamp <- fit$key[,.(selection,model)]
  weights <- fit$weights
  keep <- rowSums(weights)>0
  chrom <- panel$sites$chrom[keep]
  counts <- panel$counts[keep,,drop=FALSE]
  weighted <- lapply(1:2,function(j)group_means(counts,weights[keep,j],chrom))
  stopifnot(min(unlist(weighted))>0)
  check <- effects[selection==subset & model==design & summary=="ratio"]
  for (scale in c("cpm","dm","rx")) {
    factor <- panel$meta[[paste0(scale,"_factor")]]
    signal <- lapply(weighted,function(x)log2(sweep(x,2L,factor,"*")))
    high <- signal[[1L]][1L,]
    low <- signal[[2L]][1L,]
    summary[[paste(subset,scale)]] <- cbind(stamp,scale,panel$meta[,.(gsm,cell,mark,rep)],
                high_log2=high,low_log2=low,difference=high-low)
    groups <- lapply(signal,function(s)panel_changes(panel,s))
    for (assay in names(groups[[1L]])) {
      for (comparison in colnames(groups[[1L]][[assay]])) {
        difference <- groups[[1L]][[assay]][,comparison]-groups[[2L]][[assay]][,comparison]
        limits <- omission_bounds(difference[1L],difference[-1L])
        expected <- check[mark==assay & contrast==comparison]
        stopifnot(nrow(expected)==1L,max(abs(c(difference[1L],limits)-
                     c(expected$estimate,expected$chr_low,expected$chr_high)))<1e-7)
        for (j in 1:2) {
          response <- groups[[j]][[assay]][,comparison]
          bounds <- omission_bounds(response[1L],response[-1L])
          id <- paste(subset,scale,assay,comparison,j)
          responses[[id]] <- cbind(stamp,data.table(scale,mark=assay,contrast=comparison,group=labels[j],
               estimate=response[1L],chr_low=bounds[1L],chr_high=bounds[2L],n_chrom=length(response)-1L,
               n_in_group=sum(weights[,j]>0),effective=1/sum(weights[,j]^2),
               high_minus_low=difference[1L],diff_chr_low=limits[1L],diff_chr_high=limits[2L]))
        }
      }
    }
  }

  # 27l.3  Resample the chromosomes, keeping both arms together ----
  # A window can belong to both arms across different rotations. Count
  # that overlap explicitly. Report relative-frequency intervals only
  # if both rates are positive in at least 97.5% of the draws.
  denominator <- chromosome_totals(weights,panel$sites$chrom,draws)
  stopifnot(min(denominator)>0)
  active <- weights[,1L]>0
  reference <- weights[,2L]>0
  for (scale in names(events)) {
    for (event in names(events[[scale]])) {
      flag <- events[[scale]][[event]]
      freq <- as.vector(crossprod(weights,as.numeric(flag)))
      boot <- chromosome_totals(weights*flag,panel$sites$chrom,draws)/denominator
      bounds <- quantile(boot[,1L]-boot[,2L],c(.025,.975))
      positive <- boot[,1L]>0 & boot[,2L]>0
      relative <- if (mean(positive)>=.975) quantile(boot[positive,1L]/boot[positive,2L],c(.025,.975)) else rep(NA_real_,2L)
      estimates[[paste(subset,scale,event)]] <- cbind(stamp,data.table(contrast="EV",scale,measure=event,n_reps=ncol(total),
          n_high=sum(active),n_low=sum(reference),overlap=sum(active & reference),
          count_high=sum(active & flag),count_low=sum(reference & flag),rate_high=freq[1L],rate_low=freq[2L],
          diff=freq[1L]-freq[2L],chr_low=bounds[1L],chr_high=bounds[2L],
          ratio=if(freq[2L]>0)freq[1L]/freq[2L] else NA_real_,ratio_low=relative[1L],ratio_high=relative[2L],
          positive_draws=sum(positive),total_draws=nrow(draws)))
    }
  }
}
results <- rbindlist(responses)
print(results[mark=="tri" & contrast=="EV",.(selection,scale,group,estimate,chr_low,chr_high,high_minus_low)])
print(rbindlist(estimates)[measure=="gain",.(selection,scale,n_high,n_low,overlap,rate_high,rate_low)])
write_precise(results,file.path(out,"conway_ev_group_effects.tsv"))
write_precise(rbindlist(estimates),file.path(out,"conway_ev_group_events.tsv"))
write_precise(rbindlist(summary),file.path(out,"conway_ev_group_libraries.tsv.gz"))
cat("Saved group and individual-site changes in",out,"\n")
