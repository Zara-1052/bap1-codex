# 29_dna_counts/weighted_outcomes.R
# The fixed H3K36me2 assignment comes from the earlier side or
# summit analysis. Pool order and the chromosome resampling scheme
# are shared with 29s14.
source("29_sides/dna_panels.R")
source("29_dna_counts/dyad_measurements.R")
sample_signal <- function(table,sample_id) {
  fields <- c("mc","hmc","full","unknown","depth","excluded")
  present <- fields[paste0(fields,"_",sample_id[1L]) %in% names(table)]
  values <- setNames(lapply(present,function(mark) {
    x <- as.matrix(table[,paste0(mark,"_",sample_id),with=FALSE])
    colnames(x) <- sample_id
    x
  }),present)
  values$sum <- values$mc+values$hmc
  values[c("mc","hmc","sum",setdiff(present,c("mc","hmc")))]
}

# Given two vectors of weighted pool averages and draw-by-pool
# contrasts, estimate effects in four cohorts, then the two
# differences between cohorts. Adult pairs align by batch and
# sex. Pairing P12 suffixes reproduces the historical analysis.
# The unpaired intervals do not assume a physical donor match.
pool_contrasts <- function(upper,lower,draws,mark) {
  read_count <- mark %in% c("depth","excluded")
  multiplier <- if (read_count) 1 else 100
  units <- if (read_count) "reads_per_dyad" else "percentage_points"
  upper <- upper*multiplier
  lower <- lower*multiplier
  values <- upper-lower
  resampled <- draws*multiplier
  stopifnot(all(is.finite(values)),all(is.finite(resampled)),length(values)==nrow(dna_roster))
  observations <- data.table(base=mark,units=units,sample=dna_roster$sample_id,upper=upper,
           lower=lower,contrast=values)
  estimate <- paired <- genomic <- list()
  for (name in names(dna_contrasts)) {
    i <- dna_contrasts[[name]]
    n <- length(i)%/%2L
    ctrl <- i[seq_len(n)]
    mut <- i[n+seq_len(n)]
    change <- library_effect(values[i],resampled[,i])
    paired[[name]] <- values[mut]-values[ctrl]
    genomic[[name]] <- rowMeans(resampled[,mut]-resampled[,ctrl])
    estimate[[name]] <- cbind(cohort=name,
       upper_change=mean(upper[mut])-mean(upper[ctrl]),
       lower_change=mean(lower[mut])-mean(lower[ctrl]),change)
  }
  for (comparison in list(c("P12","adult"),c("adult_B1","adult_B2"))) {
    before <- comparison[1L]
    after <- comparison[2L]
    title <- paste(after,"minus",before,sep="_")
    interval <- welch_limits(list(paired[[after]],-paired[[before]]))
    same_draw <- genomic[[after]]-genomic[[before]]
    limits <- as.numeric(quantile(same_draw,c(.025,.975),type=7))
    estimate[[title]] <- data.table(cohort=title,estimate=interval[1L],low=interval[2L],high=interval[3L],
                                  chr_low=limits[1L],chr_high=limits[2L])
  }
  results <- cbind(base=mark,units=units,rbindlist(estimate,fill=TRUE))
  list(effects=results,samples=observations)
}

# Save which genomic draws were used, one matrix per distinct list
# of occupied chromosomes. The original seed restarts for each list.
chromosome_panel <- function(membership) {
  active <- sort(unique(membership),method="radix")
  list(label=paste(active,collapse=","),weights=chromosome_draws(active,seed=878839L,draws=3000L))
}
