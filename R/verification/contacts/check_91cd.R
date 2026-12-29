# Rscript verification/contacts/check_91cd.R
source("verification/contacts/compare.R")
audit <- "../reviews/opus_audit/align_filters/results"
out <- "91_alignment/tables"
checks <- list()
# Release tables use pandas round after scaling and ties-to-even. Preserve
# each discrete decision. Unrounded shares use a 1e-13 absolute tolerance
# for double log2 and CSV transfer.
files <- list(library_qc="lib",library_qc_by_genotype=c("mark","genotype"),
  library_qc_mut_minus_ctrl_by_pair=c("mark","pair"),span_tail_extrapolation="lib",
  class_effects_by_pair=c("mark","setting","pair"),class_filter_deltas=c("baseline","mark","setting","class"),
  class_effects_compact=c("mark","class"),lowmapq_class_composition=c("mark","setting"))
for (name in names(files)) {
    f <- paste0(name,".tsv")
    a <- fread(file.path(out,f))
    b <- fread(file.path(audit,f),na.strings=c("","NA"))
    if ("note" %in% names(b)) b[,note:=NULL]
    precision <- if (name=="span_tail_extrapolation") 5L else 4L
    full <- name %in% c("library_qc","class_effects_by_pair","class_filter_deltas")
    if (!full) for (field in names(b)[vapply(b,is.numeric,TRUE)])
        set(a,j=field,value=round(a[[field]]*10^precision)/10^precision)
    exact <- grep("^(h[0-9]+|n_.*|median_span|span_max)$",names(b),value=TRUE)
    checks[[name]] <- check_columns(a,b,name,keys=files[[name]],tolerance=if (full) 1e-13 else 0,exact=exact)
}
# Check the numerator, denominator and overlay sums against the independent
# 22d measurements for every laboratory-matched primary public archive.
counts <- fread(file.path(out,"class_counts.tsv"))
lookup <- fread(file.path(out,"libraries.tsv"))[kind=="public",lib]
all22 <- fread("22_ubiquitin/tables/class_counts.tsv")[library %in% lookup]
setnames(all22,"library","lib")
fields <- c("n_quiet_inter","n_quiet_genic","n_flank","n_ub_other","n_active","n_bivalent",
           "n_me3_only","n_unreadable","n_ov_up","n_ov_down","n_ov_invariant")
x <- counts[setting=="Q30D" & lib %in% lookup]
checks$dedup <- check_columns(x,all22,"Q30D vs 22d",keys="lib",fields=fields)
raw <- all22[,c("lib",paste0("dup_",fields)),with=FALSE]
setnames(raw,c("lib",fields))
checks$all <- check_columns(counts[setting=="Q30" & lib %in% lookup],raw,"Q30 vs 22d",keys="lib",fields=fields)
# 91e additionally checks the original class-0/1 maps and 91f checks
# all available pooled discrete site counts.
stopifnot(nrow(x)==length(lookup),all(counts$n_autosomal>=counts$n_readable))
write_comparisons(checks,"91cd.tsv")
