# 25_ring1b/section_25ac_unmatched_dna.R
# Does the unweighted DNA difference change when the RING1B criterion changes?
# Unit    One screened age-gain window and its held-out adult DNA measurement.
# Inputs  25ab RING1B decisions and the four 45l age screens.
# Outputs 25_ring1b/tables/windows/ individual memberships, effects and first-screen counts.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ac_unmatched_dna.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "25_ring1b/tables/windows"
ring <- readRDS(file.path(out,"window_effects.rds"))
windows <- as.data.table(readRDS("45_acquisition/tables/windows.rds"))
choices <- ring$flags
screens <- c("11","12","21","22")
stopifnot(identical(windows$chrom,ring$effects$chrom),all(windows$start==ring$effects$start))

# 25ac.1  Reproduce the quoted first-screen proportion ----
# This descriptive frequency includes acetylation losses. Excluding
# those windows, as in the comparison below, changes its denominator.
quoted <- rbindlist(lapply(names(choices),function(name) {
  selected <- windows$gain11 & windows$flag_k4 & choices[[name]]
  data.table(definition=name,n=sum(selected),below=sum(windows$total_adult11[selected]< -5),
             with_ac_loss=sum(windows$flag_ac_loss[selected]))
}))
print(quoted)
write_precise(quoted,file.path(out,"first_screen.tsv"))

# 25ac.2  Now require mutually exclusive arms ----
# KR means both histone increases without a loss of H3K27ac.
# The comparison arm requires H3K27ac loss without the joint increase.
# Holdout DNA is adult mutant minus control in percentage points.
membership <- function(gain,ring) {
  k4_ring <- windows$flag_k4 & ring
  loss <- windows$flag_ac_loss
  list(KR=gain & k4_ring & !loss,Ac=gain & loss & !k4_ring,
       both=gain & k4_ring & loss,neither=gain & !k4_ring & !loss)
}
first <- membership(windows$gain11,choices$orig_p1p2p3)
print(windows[first$KR][1:3,.(chrom,start,total_adult11,flag_ac_loss,flag_ring,flag_k4)])
cat("Original screen 11 unmatched difference in points",
    mean(windows$total_adult11[first$KR])-mean(windows$total_adult11[first$Ac]),"\n")

# 25ac.3  Trace retained, dropped and newly added windows ----
# Keep each screen separate through selection and subtraction. An
# absent subgroup has no mean. The final mean weights all screens
# equally. This screening question does not re-estimate 45's weights.
summary <- assignments <- list()
for (screen in screens) {
  gain <- windows[[paste0("gain",screen)]]
  y <- windows[[paste0("total_adult",screen)]]
  original <- membership(gain,choices$orig_p1p2p3)$KR
  stopifnot(all(is.finite(y[gain])))
  for (name in names(choices)) {
    arms <- membership(gain,choices[[name]])
    kr <- arms$KR
    ac <- arms$Ac
    retained <- kr & original
    dropped <- !kr & original
    added <- kr & !original
    stopifnot(all(kr+ac+arms$both+arms$neither==gain))
    tag <- paste(screen,name,sep="_")
    assignments[[tag]] <- lapply(arms,which)
    summary[[tag]] <- data.table(screen,definition=name,n_gain=sum(gain),n_KR=sum(kr),n_Ac=sum(ac),
         KR_retained_from_orig=sum(retained),KR_dropped_from_orig=sum(dropped),KR_added=sum(added),
         jaccard_vs_orig=sum(retained)/max(sum(kr | original),1L),
         mean_T_KR=mean(y[kr]),mean_T_Ac=mean(y[ac]),KR_minus_Ac=mean(y[kr])-mean(y[ac]),
         mean_T_KR_retained=mean(y[retained]),mean_T_KR_dropped=mean(y[dropped]),
         mean_T_KR_added=mean(y[added]),frac_KR_below_minus5=mean(y[kr]< -5))
  }
}
by_screen <- rbindlist(summary)
fields <- setdiff(names(by_screen),c("definition","screen","n_gain","frac_KR_below_minus5"))
by_definition <- by_screen[,lapply(.SD,mean,na.rm=TRUE),by=definition,.SDcols=fields]
print(by_definition[,.(definition,n_KR,n_Ac,jaccard_vs_orig,KR_minus_Ac)])
saveRDS(list(sites=windows[,.(chrom,start)],arms=assignments),file.path(out,"arm_membership.rds"))
write_precise(by_screen,file.path(out,"by_screen.tsv"))
write_precise(by_definition,file.path(out,"mean_across_screens.tsv"))
cat("Saved all four screens and seven criteria in",out,"\n")
