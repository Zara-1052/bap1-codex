# 69_granule_dna/section_69gd09_merged_support.R
# Do granule cells gain total protection in both laboratory chromatin groups?
# Unit    One CpG after pooling strands within each chemical assay.
# Inputs  69gd05 counts, 69gd06 sites and remapped Methbase observations.
# Outputs 69_granule_dna/tables/{merged_chemistry,merged_coverage}.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd09_merged_support.R

source("69_granule_dna/strand_estimators.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
sites <- readRDS(file.path(out,"sites.rds"))
counts <- read_granule_counts(panels,"all","main")
measure <- granule_rates(counts)

# 1. Require a call in all four chemical libraries and five in each
# mapped Methbase track. BS and OxBS can contribute different strands.
# Compare both processed tracks with the raw subset on identical sites.
common <- sites$reference_ok & measure$minimum$any>=1L
screen11 <- granule_populations(sites$masks,"11")
kr <- which(screen11$gain_KR & common)
total_C <- counts[kr,,"plus","C"]+counts[kr,,"minus","C"]
depth <- measure$depth[kr,,"plus"]+measure$depth[kr,,"minus"]
levels <- 100*total_C/depth
print(head(cbind(sites$id[kr,],levels)))
h <- levels[,c(1,3)]-levels[,c(2,4)]
print(colMeans(h<0))
stopifnot(all(levels==measure$merged[kr,]))
print(colMeans(levels[,c(1,3)]-sites$reference[kr,]))

# 2. KR requires gains of H3K4me3 and RING1B in the lab without loss
# of H3K27ac. Ac requires low H3K27ac change without the joint gains.
# Neither group was selected by its measurement in the granule sample.
coverage <- summaries <- list()
for (group in c("gain","gain_KR","gain_Aclow")) {
  by_screen <- list()
  for (screen in granule_screens) {
    membership <- granule_populations(sites$masks,screen)[[group]]
    ids <- which(membership & common)
    smallest <- length(ids)-max(tabulate(sites$id$chrom[ids],nbins=19L))
    if (smallest<100L) stop(group," ",screen," lacks merged support")
    coverage[[length(coverage)+1L]] <- data.frame(group,screen,sites=length(ids),smallest)
    estimators <- merged_estimates(sites,measure,ids,"any")
    by_screen[[screen]] <- do.call(cbind,lapply(c(estimators$T,estimators$M,estimators$H),age_changes))
  }
  result <- fold_interval(by_screen)
  result$assay <- rep(c("T","T","T","M","H","H"),each=3L)
  result$endpoint <- rep(c("total","Methbase","vs_Methbase","total","total","negative"),each=3L)
  summaries[[group]] <- data.frame(group,result)
}
estimates <- do.call(rbind,summaries)
support <- do.call(rbind,coverage)
print(support)
print(subset(estimates,measure=="change"))
write_precise(support,file.path(out,"merged_coverage.tsv"))
write_precise(estimates,file.path(out,"merged_chemistry.tsv"))
cat("Saved pooled-strand means and the percentage of negative H estimates in",out,"\n")
