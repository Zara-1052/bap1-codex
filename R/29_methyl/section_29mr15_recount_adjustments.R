# 29_methyl/section_29mr15_recount_adjustments.R
# Can the K36me3-adjusted contrasts be recovered by differencing the individual assays first?
# Unit    one mean-log contrast based on eight or four libraries, with repeated memberships held fixed
# Inputs  29mr07 count-based scores, 29mr12 weights, 29mr13 models and 29mr14 support
# Outputs 29_methyl/tables/ methyl_tri_compact.tsv and methyl_tri_verification.tsv
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr15_recount_adjustments.R

library(data.table)
setDTthreads(1L)
source("29_methyl/k36_adjustment.R")
source("29_methyl/outcomes.R")
out <- methyl_root
support <- fread(file.path(out,"third_mark_support.tsv"),dec=".")
records <- list()

# 29mr15.1  Difference control and mutant within each location ----
# For a mean-log profile these differences commute with fixed
# linear weighting. This shortcut would be invalid for ratios
# of pooled densities. Use the identical held library columns.
for (population in c("main","genes")) {
  assays <- readRDS(file.path(out,paste0("assays_",population,".rds")))
  for (suite in names(k36_tests)) {
    name <- paste0("methyl_tri_",population,"_",suite,"_effects.tsv")
    effects <- fread(file.path(out,name),dec=".")[mode!="unique" & scale=="meanlog"]
    mass <- tri_weights(population,suite)
    stopifnot(setequal(mass$kind,effects$kind))
    for (method in sort(unique(mass$kind))) {
      w <- arm_weights(mass[kind==method],assays$key$landmark)
      for (label in names(assays$observed)) {
        x <- assays$observed[[label]]$meanlog
        use <- 1:4
        if (suite=="component" && label=="adult") use <- if (endsWith(method,"_A")) 3:4 else 1:2
        delta <- rowMeans(x[,use+4L])-rowMeans(x[,use])

        # 29mr15.2  Apply one signed weight to each gene or site ----
        # Compare the result with the fitted library contrasts.
        # The two intervals still refer to different uncertainty sources.
        expected <- effects[kind==method & outcome==label][match(primary_comparisons,contrast)]
        signed <- w%*%t(four_comparisons[primary_comparisons,])
        check <- as.vector(crossprod(signed,delta))
        stopifnot(max(abs(check-expected$estimate))<1e-9)
        records[[length(records)+1L]] <- cbind(population=population,suite=suite,
          expected[,.(kind,outcome,contrast,estimate,low,high,chr_low,chr_high)],
          check=check,sample_size=length(use))
      }
    }
  }
}
table <- rbindlist(records)
counts <- table[,.(verified=.N,max_difference=max(abs(check-estimate))),by=.(population,suite,kind)]
verified <- merge(support,counts,by=c("population","suite","kind"))
stopifnot(nrow(verified)==nrow(support))
print(verified[,.(checked=sum(verified),max_error=max(max_difference)),by=population])
write_precise(table,file.path(out,"methyl_tri_compact.tsv"))
write_precise(verified,file.path(out,"methyl_tri_verification.tsv"))
cat("Saved",nrow(table),"direct reductions in",out,"\n")
