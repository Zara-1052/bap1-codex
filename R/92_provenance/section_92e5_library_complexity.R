# 92_provenance/section_92e5_library_complexity.R
# Does the variation across RING1B pairs follow differences in repeat fractions?
# Unit  one library or genotype pair, with and without duplicate removal
# Inputs  92e3 per-pair effects, 92e4 mask counts, 25i3 fragment variants
# Outputs  92_provenance/tables/compartment/{complexity_*,parity_maxima,cre_areas}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92e5_library_complexity.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "92_provenance/tables/compartment"
effects <- fread(file.path(out,"ring_units.tsv"))
retention <- fread(file.path(out,"ring_retention.tsv"))
area <- fread(file.path(out,"cre_class_territory.tsv"))
variants <- fread("25_assays/tables/direction/fragment_parity_effects.tsv")
classes <- c("quiet_inter","quiet_genic","flank","ub_other","active","bivalent",
             "me3_only","quiet","me3_only_minus_quiet")

# 92e5.1  Compare the two stages of the earlier filtering change -----------
# These two differences use the original mixed assay grouping. The
# forward-read subset and the sign of TLEN select slightly different pairs.
m <- variants[unit=="mean"]
comparisons <- melt(m,id.vars=c("mark","version"),measure.vars=classes)
wide <- dcast(comparisons,mark+variable~version,value.var="value")
maxima <- wide[,.(opus_vs_forward=max(abs(opus-full_fwd1)),
                  forward_vs_full=max(abs(full_fwd1-full))),by=mark]
positive <- area[startsWith(measure,"cre_") & bases>0,.(measure,bases,Mb=bases/1e6)]
print(maxima)
print(positive)
write_precise(maxima,file.path(out,"parity_maxima.tsv"))
write_precise(positive,file.path(out,"cre_areas.tsv"))

# 92e5.2  Compare the coordinate-retention ratio with the class change ----
# Both ratios are mutant over control. This uses the unmatched class
# change. The four units are the three August pairs and the April pair.
shares <- dcast(retention[version=="full_dedup"],unit~genotype,value.var="unique_frac")
shares[,gap:=log2(mut/ctrl)]
pairs <- merge(shares,effects[version=="full_dedup"],by="unit",all=TRUE)
stopifnot(nrow(pairs)==4L,all(abs(pairs$gap-pairs$log2_unique_frac_mut_over_ctrl)<1e-12))
print(pairs[,.(unit,ctrl,mut,gap,me3_only_minus_quiet,active_minus_quiet)])
# At equal retention the predictor is zero, so the fitted effect is the
# intercept. Shared library quality can affect both axes. With four
# points this is a descriptive comparison, not a causal correction.
fit <- lm(me3_only_minus_quiet~gap,data=pairs)
active_fit <- lm(active_minus_quiet~gap,data=pairs)
regressions <- rbindlist(lapply(list(me3_only=fit,active=active_fit),function(model) {
    d <- model.frame(model)
    data.table(n=nrow(d),intercept=unname(coef(model)[1]),slope=unname(coef(model)[2]),
               r=cor(d[[1]],d$gap),df=df.residual(model))
}),idcol="contrast")
pairs[,`:=`(fitted_me3=fitted(fit),residual_me3=residuals(fit),
           fitted_active=fitted(active_fit),residual_active=residuals(active_fit))]
print(regressions)
write_precise(pairs,file.path(out,"complexity_pairs.tsv"))
write_precise(regressions,file.path(out,"complexity_fits.tsv"))
cat("Saved library complexity checks in",out,"\n")
