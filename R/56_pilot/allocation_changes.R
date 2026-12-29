# 56_pilot/allocation_changes.R
# The favored-minus-other gap equals discordance frequency F (percent)
# times orientation imbalance O (from -1 to +1). Apportion the change
# with midpoint weights so the two contributions add to the full gap.
source("56_pilot/allocation_counts.R")
change_in_gap <- function(control,mutant) {
  before <- control[,"fraction_favored_percent"]/50-1
  after <- mutant[,"fraction_favored_percent"]/50-1
  old <- control[,"discordant_percent"]
  new <- mutant[,"discordant_percent"]
  freq <- (new-old)*(before+after)/2
  side <- (after-before)*(new+old)/2
  change <- mutant-control
  stopifnot(max(abs(change[,"gap_pp"]-freq-side))<1e-8)
  cbind(gap_change=change[,"gap_pp"],frequency_component=freq,orientation_component=side,
        delta_log2_odds=change[,"log2_odds"],delta_discordance=change[,"discordant_percent"],
        delta_favored=change[,"fraction_favored_percent"],delta_mean_T=change[,"mean_T"])
}
# Compare only identical written words. A missing cross product in
# either direction makes the ratio undefined. Keep that omission visible.
matched_allocation <- function(control,mutant) {
  a <- allocation_totals(control$data$cell)
  b <- allocation_totals(mutant$data$cell)
  values <- matrix(NA_real_,20L,6L,dimnames=list(c("full",autosomes),
        c("eightmer","MH","n_motifs","matched_mass","product","effective_motifs")))
  for (omit in 0:19) {
    z <- pool_motifs(allocation_omit(b,omit),allocation_omit(a,omit))
    if (length(z)) values[omit+1L,] <- z
  }
  values
}
# Each interval uses variation across chromosomes after averaging
# the specified screens. Pair 1 uses second adult control masks.
allocation_summary <- function(data) {
  group <- data[1,c("sample","coverage","group","class_name","term")]
  pair <- pilot_batch[match(group$sample,pilot_ids)]
  screens <- if (group$sample=="mutant_minus_control")
        list(pair1=pair_screens(1),pair2=pair_screens(2),average=age_screens) else
        list(individual=pair_screens(pair))
  dplyr::bind_rows(lapply(names(screens),function(label) {
    choice <- screens[[label]]
    index <- match(choice,data$screen)
    if (anyNA(index)) return(NULL)
    values <- as.matrix(data[index,c("full",autosomes)])
    mean <- matrix(colMeans(values),ncol=1,dimnames=list(NULL,"effect"))
    bounds <- genomic_interval(mean)
    data.frame(group,summary=label,bounds[,-1],split_low=min(values[,1]),split_high=max(values[,1]))
  }))
}
