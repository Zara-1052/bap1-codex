# 65_methylation_panels/section_65p12_peak_odds.R
# Are GST losses enriched at Polycomb-like peaks, and how specific are they?
# Unit    One tested GST peak, or an autosome for the uncertainty interval.
# Inputs  65p05 GST classes, 65p06 chromosome draws.
# Outputs 65_methylation_panels/tables/ peak_odds.tsv, peak_odds_bed.tsv,
#         peak_odds_inputs.rds, peak_comparators.tsv and strength_adjustment.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p12_peak_odds.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/autosome_resampling.R")
source("65_methylation_panels/polycomb_odds.R")
g <- read_panel_file("gst_states.rds")
draws <- read_panel_file("gene_bootstrap.rds")$draws
definitions <- c("Repressed_Promoter+Polycomb+Bivalent (section 30 broad)",
                 "Repressed_Promoter+Polycomb (section 30 strict)","any H3K27me3 peak overlap")
directions <- c("MeCP2 Down","MeCP2 Up")
comparators <- c("below threshold (FDR>=0.05)","strict invariant (FDR>=0.5)")

# 1. Include all below-threshold peaks as the first comparator. The
# sample OR is a cross product. Fisher's exact test supplies the p value.
# A large OR can coexist with most losses lying outside the marked set.
dn <- g$mecp2_class==directions[1]
up <- g$mecp2_class==directions[2]
ns <- g$mecp2_class=="Not Significant"
stopifnot(all(ns==(g$FDR>=alpha)))
primary <- odds_cells(dn,ns,g$pc_broad)
n <- colSums(primary)
print(n)
cat("Sample OR",sample_or(n),"and Fisher p",two_sided(n),"\n")
cat("Share of losses in the broad set",n[1]/sum(dn),"\n")
cat("Share of all broad peaks called losses",n[1]/sum(g$pc_broad),"\n")

# 2. A stronger peak may be easier to call. Divide all tested peaks
# into deciles of concentration before excluding the opposite direction.
# Check both choices of comparator and three definitions of a marked peak.
conc <- quantile_group(g$Conc)
print(conc$boundary)
example <- mh_estimate(primary,conc$id)
print(example$terms)
cat("Mantel–Haenszel OR",example$ratio,"\n")
compare_peaks <- function(flag,version) {
  records <- terms <- intervals <- list()
  for (j in seq_along(flag)) for (i in 1:2) for (k in 1:2) {
    case <- g$mecp2_class==directions[i]
    comparator <- if (k==1L) ns else ns & g$FDR>=.5
    cells <- odds_cells(case,comparator,flag[[j]])
    total <- colSums(cells)
    mh <- mh_estimate(cells,conc$id)
    boot <- chromosome_odds(cells,g$chr,draws)
    id <- paste(version,j,i,k,sep="_")
    records[[id]] <- data.frame(polycomb_definition=definitions[j],case=directions[i],comparator=comparators[k],
      case_polycomb=total[1],case_other=total[2],comp_polycomb=total[3],comp_other=total[4],
      pct_case_in_polycomb=100*total[1]/sum(case),pct_comp_in_polycomb=100*total[3]/sum(comparator),
      pct_polycomb_peaks_that_are_case=100*total[1]/(total[1]+total[3]),
      OR_fisher=sample_or(total),p_fisher=two_sided(total),OR_MH_conc_deciles=mh$ratio,
      OR_autosome_chrom_boot_lo=boot$limits[1],OR_autosome_chrom_boot_hi=boot$limits[2],
      n_kept=sum(boot$kept))
    terms[[id]] <- mh$terms
    intervals[[id]] <- boot
  }
  list(table=bind_rows(records),strata=terms,intervals=intervals)
}
original <- compare_peaks(list(g$pc_broad,g$pc_strict,g$H3K27me3),"lab")
bed <- compare_peaks(list(g$bed_state %in% polycomb,g$bed_state %in% polycomb[1:2],g$me3_bed),"bed")
print(original$table)
write_precise(original$table,file.path(panel_dir,"peak_odds.tsv"))
write_precise(bed$table,file.path(panel_dir,"peak_odds_bed.tsv"))

# 3. The heatmap compares losses with gains. The primary comparison
# omits gains from the denominator. Also report the share of losses
# among *all* marked peaks and the effect of the artificial query shift.
cases <- list(broad=g$pc_broad,me3=g$H3K27me3,broad_bed=g$bed_state %in% polycomb,
              shifted_query=g$shifted_state %in% polycomb)
alternative <- bind_rows(lapply(names(cases),function(label) {
  flag <- cases[[label]]
  bind_rows(lapply(c("NS","Up"),function(which) {
    control <- if (which=="NS") ns else up
    n <- colSums(odds_cells(dn,control,flag))
    data.frame(label,comparator=which,losses=sum(dn),marked_loss=n[1],other_loss=n[2],
       marked_control=n[3],other_control=n[4],OR=sample_or(n),p=two_sided(n),
       marked_total=sum(flag),pct_down_all=100*n[1]/sum(flag),pct_down_in_comparison=100*n[1]/(n[1]+n[3]),
       median_conc=median(g$Conc[flag]),median_conc_NS=median(g$Conc[flag & ns]))
  }))
}))
print(alternative)
write_precise(alternative,file.path(panel_dir,"peak_comparators.tsv"))

# 4. The independent reviewer used ranks for deciles within Down+NS
# and raw values for deciles defined across all peaks. This comparison
# uses no half-count correction. Neither strength measure is independent
# of the response, since both contain control measurements.
keep <- dn | ns
strength <- groups <- terms <- list()
for (field in c("Conc","Conc_ctrl")) for (population in c("comparison","all")) {
  use <- if (population=="all") rep(TRUE,nrow(g)) else keep
  bins <- quantile_group(g[[field]][use],equal_count=population=="comparison")
  group <- rep(NA_integer_,nrow(g))
  group[use] <- bins$id
  m <- mh_estimate(primary,group,"none")
  b <- mh_estimate(odds_cells(dn,ns,cases$broad_bed),group,"none")
  id <- paste(field,population)
  strength[[id]] <- data.frame(field,population,OR=m$ratio,OR_bed=b$ratio,n_strata=nrow(m$terms),
     median_down=median(g[[field]][dn]),median_ns=median(g[[field]][ns]),
     median_pc_ns=median(g[[field]][ns & g$pc_broad]),
     median_unmarked_ns=median(g[[field]][ns & g$chromatin_state=="Unmarked"]))
  groups[[id]] <- group[keep]
  terms[[id]] <- m$terms
}
adjusted <- bind_rows(strength)
print(adjusted)
write_precise(adjusted,file.path(panel_dir,"strength_adjustment.tsv"))
saveRDS(list(conc=conc,original=original,bed=bed,groups=groups,terms=terms),
        file.path(panel_dir,"peak_odds_inputs.rds"))
cat("Saved 12 comparisons for each coordinate convention in",panel_dir,"\n")
