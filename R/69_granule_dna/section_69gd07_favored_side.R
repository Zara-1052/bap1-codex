# 69_granule_dna/section_69gd07_favored_side.R
# Does the favored strand gain more total modification from P7 to P21?
# Unit    Paired sides of the same mm10 CpG, observed at both ages by BS.
# Inputs  69gd05 primary counts and 69gd06 site, screen and strand assignments.
# Outputs 69_granule_dna/tables/{gain11,aligned_screens,aligned_change}.tsv.gz.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd07_favored_side.R

source("69_granule_dna/strand_estimators.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
phase <- "all"
rule <- "main"
cutoff <- 1L
sites <- readRDS(file.path(out,"sites.rds"))
counts <- read_granule_counts(panels,phase,rule)
measure <- granule_rates(counts)
bs <- measure$profile$T

# 1. Screen 11 uses only laboratory control DNA to select normal gains
# of at least 20 points. Require one observation on each side in each
# external BS library. Then restrict to jointly favored sequences.
gain <- sites$masks[,"gain_11"]
paired <- measure$minimum$BS>=cutoff
sign <- sites$sign$aligned
eligible <- gain & paired & sign!=0L
print(table(gain,paired,sign))
excluded <- which(gain & !eligible)
print(head(data.frame(sites$id[excluded,],paired=paired[excluded],orientation=sign[excluded])))
ids <- which(eligible)
favored <- oriented_rates(bs,ids,sign)
change <- favored$gap[,"P21"]-favored$gap[,"P7"]
pairs <- data.frame(sites$id[ids,],A=sites$design[ids,"A"],TM=sites$design[ids,"TM"],
    favored=ifelse(sign[ids]>0,"plus","minus"),P7_high=favored$higher[,"P7"],
    P7_low=favored$lower[,"P7"],P7_gap=favored$gap[,"P7"],P21_high=favored$higher[,"P21"],
    P21_low=favored$lower[,"P21"],P21_gap=favored$gap[,"P21"],gap_change_points=change)
print(head(pairs))
print(counts[ids[1],c("P7_BS","P21_BS"),,])
write_precise(pairs,file.path(out,"gain11.tsv.gz"))
cat(sprintf("Screen 11 at %d gain sites has a mean change of %+.4f points\n",nrow(pairs),mean(change)))

# 2. A direct gain-minus-loss comparison distinguishes an increase
# particular to normal gains from a more general shift. Treat the four
# screens as reuses of the same external libraries.
screen_estimates <- list()
rows <- list()
for (screen in granule_screens) {
  sets <- granule_populations(sites$masks,screen)
  gaps <- list()
  for (group in c("gain","loss")) {
    i <- which(sets[[group]] & paired & sign!=0L)
    chr <- sites$id$chrom[i]
    # Require at least 100 contributing sites even after deleting
    # the largest chromosome. We do not select on the observed gap.
    minimum <- length(i)-max(tabulate(chr,nbins=19L))
    if (minimum<100L) stop(screen," ",group," leaves ",minimum," sites")
    rates <- oriented_rates(bs,i,sign)
    summaries <- gap_estimates(chr,rates)
    gaps[[group]] <- age_changes(summaries$gap)
    rows[[length(rows)+1L]] <- data.frame(screen,group,sites=length(i),minimum,
               endpoint=c("higher","lower","gap","conditional_log2"),
               do.call(rbind,lapply(summaries,function(m) age_changes(m)[1,])),row.names=NULL)
  }
  difference <- gaps$gain-gaps$loss
  screen_estimates[[screen]] <- cbind(gaps$gain,gaps$loss,difference)
}
by_screen <- do.call(rbind,rows)
print(subset(by_screen,endpoint=="gap"))
stopifnot(abs(mean(change)-screen_estimates[["11"]][1,3])<1e-9)

# 3. Average matched screens for each omission. The genomic interval
# uses 18 degrees of freedom and holds the preparations fixed.
result <- fold_interval(screen_estimates)
result$group <- rep(c("gain","loss","gain_minus_loss"),each=3L)
print(result)
write_precise(by_screen,file.path(out,"aligned_screens.tsv.gz"))
write_precise(result,file.path(out,"aligned_change.tsv.gz"))
cat("Saved the supported sites and age changes in",out,"\n")
