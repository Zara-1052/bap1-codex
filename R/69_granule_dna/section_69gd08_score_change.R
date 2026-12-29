# 69_granule_dna/section_69gd08_score_change.R
# Does the continuous DNMT3A association change across all eligible sequences?
# Unit    One unweighted CpG, using forward minus reverse protection.
# Inputs  69gd05 counts and 69gd06 design, eligibility and screen assignments.
# Outputs 69_granule_dna/tables/{score_11.tsv,common_score_change.tsv,score_11_moments.rds}.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd08_score_change.R

source("69_granule_dna/strand_estimators.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
sites <- readRDS(file.path(out,"sites.rds"))
measure <- granule_rates(read_granule_counts(panels,"all","main"))
cutoff <- 1L

# 1. Include every sequence with paired ordinary BS support in screen 11.
# A positive coefficient means the plus-minus difference increases with
# the forward-minus-reverse reference preference, in points per original SD.
bs <- measure$profile$T
selected <- sites$masks[,"gain_11"] & measure$minimum$BS>=cutoff
x <- sites$design[selected,]
y <- bs[selected,,"plus"]-bs[selected,,"minus"]
chr <- sites$id$chrom[selected]
print(head(cbind(sites$id[selected,],x,y)))
print(table(chr))
fit <- strand_regression(chr,x,y,check=TRUE)
summary <- do.call(rbind,lapply(names(fit$estimates),function(term) {
  estimates <- age_changes(fit$estimates[[term]])
  data.frame(term,sites=nrow(x),genomic_interval(estimates))
}))
print(summary)
write_precise(summary,file.path(out,"score_11.tsv"))
saveRDS(fit$crossproducts,file.path(out,"score_11_moments.rds"))

# 2. Chemistry needs an identical row set in all four assays. Keep
# signed H even when BS is below OxBS. Subtract within each omission,
# then average the four screens to preserve their genomic dependence.
by_screen <- denominators <- list()
for (screen in granule_screens) {
  ids <- which(sites$masks[,paste0("gain_",screen)] & measure$minimum$both>=cutoff)
  chr <- sites$id$chrom[ids]
  smallest <- length(ids)-max(tabulate(chr,nbins=19L))
  if (smallest<200L) stop("Too few common sites in screen ",screen)
  design <- sites$design[ids,]
  beta <- lapply(measure$profile,function(profile) {
    gap <- profile[ids,,"plus"]-profile[ids,,"minus"]
    fit <- strand_regression(chr,design,gap,check=screen=="11")
    age_changes(fit$estimates$A)
  })
  stopifnot(max(abs(beta$T-beta$M-beta$H))<1e-8)
  by_screen[[screen]] <- cbind(beta$T,beta$M,beta$H)
  denominators[[screen]] <- data.frame(screen,sites=length(ids),smallest)
}
print(do.call(rbind,denominators))
common <- fold_interval(by_screen)
common$assay <- rep(c("T","M","H"),each=3L)
print(common)
write_precise(common,file.path(out,"common_score_change.tsv"))
cat("Saved common-site coefficients and one complete model to",out,"\n")
