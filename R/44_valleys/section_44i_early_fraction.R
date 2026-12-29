# 44_valleys/section_44i_early_fraction.R
# How much of the adult RING1B gain-site effect falls in early-only low regions?
# Unit: a mutually exclusive reference state in a control split and summit group.
# Inputs: 44g states, 44h cortical labels and 46k measurements.
# Outputs: 44_valleys/tables/early_{frequency,intervals}.tsv
# Working directory: research/R
# Rscript 44_valleys/section_44i_early_fraction.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/segment_fate.R")
source("shared/precision.R")
tables <- "44_valleys/tables"
sites <- readRDS("46_ring_dna/tables/properties.rds")
labels <- data.table::fread(file.path(tables,"li_labels.tsv.gz"),data.table=FALSE)
map <- readRDS(file.path(tables,"fate_assignments.rds"))
data.table::setDTthreads(1L)
stopifnot(all(labels$panel==sites$panel),all(labels$row==sites$row),all(labels$center==sites$center))
i <- which(sites$panel=="ring")
ring <- sites[i, ]
li <- labels[i, ]
groups <- list(R_gain=ring$ring_direction=="gain",R_below=ring$ring_direction=="other")
states <- c("early_only","retained_part","no_remnant","outside","both","adult_only")

# 1. Count sites and sum signed responses on the same chromosome omissions.
# Retained part and no remnant are both included in early only. They cannot
# be added a second time when partitioning the aggregate effect.
count_by_chr <- function(y) {
  sums <- rowsum(as.numeric(y),match(ring$chrom,autosomes))
  whole <- numeric(19)
  whole[as.integer(rownames(sums))] <- sums
  c(sum(whole),sum(whole)-whole)
}
records <- estimates <- list()
for (cutoff in c(30,50)) {
  totals <- list()
  for (e in 1:2) for (a in 1:2) {
    subset <- map[map$early==e & map$late==a & map$cut==cutoff & map$panel=="ring", ]
    stopifnot(all(subset$row==ring$row))
    status <- subset$state
    response <- held_dna(ring,e,a)
    y <- response$core_total_adult
    normal <- response$core_total_normal
    for (group in names(groups)) {
      all <- groups[[group]]
      denominator <- count_by_chr(all)
      sum_all <- count_by_chr(all*y)
      included <- numeric(20)
      for (state in states) {
        in_state <- if (state=="early_only") status %in% c("no_remnant","retained_part") else status==state
        chosen <- all & in_state
        n <- count_by_chr(chosen)
        effect <- count_by_chr(chosen*y)
        if (!state %in% c("retained_part","no_remnant")) included <- included+effect
        # mean_weight contributes to the whole group's mean. The signed
        # share instead divides by the full group's summed effect.
        measures <- cbind(rate=n/denominator,mean_weight=effect/denominator,
                          neg_rate=count_by_chr(chosen & y< -5)/pmax(n,1))
        if (group=="R_gain") measures <- cbind(measures,share=effect/sum_all)
        key <- paste(group,state)
        totals[[key]][[paste(e,a)]] <- measures
        records[[length(records)+1L]] <- data.frame(cut=cutoff,early=e,late=a,group,state,
          n=n[1],n_total=denominator[1],sum_effect=effect[1],sum_all=sum_all[1],
          higher5=sum(chosen & y>5),lower5=sum(chosen & y< -5),normal_up5=sum(chosen & normal>5),
          normal_down5=sum(chosen & normal< -5),already_lower5=sum(chosen & response$core_total_P12< -5),
          H2AK119ub_gain=sum(chosen & ring$ub_direction=="gain"),early_ac=sum(chosen & ring$young_ac),
          adult_ac=sum(chosen & ring$ctrl_ac),hit_Li_hypo=sum(chosen & li$P39_cKO_hypo_401),
          hit_Li_dev=sum(chosen & li$P0_to_P39_up_401),hit_Li_rev=sum(chosen & li$P0_to_P39_down_401),
          hit_Li_me3=sum(chosen & li$P39_me3_gain_401))
      }
      stopifnot(max(abs(sum_all-included))<1e-6)
    }
  }

  # 2. Average the four assignments, then compare the rates for gained
  # and below-cutoff RING1B. Estimate the ratio interval on the log scale.
  for (state in states) {
    for (group in names(groups)) {
      summary <- fold_interval(totals[[paste(group,state)]])
      names(summary)[match(c("min_split","max_split"),names(summary))] <- c("split_low","split_high")
      estimates[[length(estimates)+1L]] <- data.frame(cut=cutoff,group,state,summary)
    }
    high <- Reduce("+",totals[[paste("R_gain",state)]])[,1]/4
    low <- Reduce("+",totals[[paste("R_below",state)]])[,1]/4
    stopifnot(min(high)>0,min(low)>0)
    interval <- genomic_interval(cbind(ratio=log(high/low),difference=high-low))
    interval[1,2:4] <- exp(interval[1,2:4])
    estimates[[length(estimates)+1L]] <- data.frame(cut=cutoff,group="gain_vs_below",state,interval)
  }
}
counts <- bind_rows(records)
summary <- bind_rows(estimates)
print(filter(summary,state=="early_only"))
write_precise(counts,file.path(tables,"early_frequency.tsv"))
write_precise(summary,file.path(tables,"early_intervals.tsv"))
cat("Region shares and contributions saved in",tables,"\n")
