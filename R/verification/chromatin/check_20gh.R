# Rscript verification/chromatin/check_20gh.R from research/R
# These reports were printed with ten significant digits. Half a final
# digit is at most 5e-10 of a nonzero value. Allow a further 2e-10 absolute
# for t functions and double-precision subtraction of nearby weighted means.
source("verification/chromatin/compare_tables.R")
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
ref <- "../investigations/fragments/results"
compare_rounded <- function(name, file, keys, measures, thresholds = list()) {
  compare_tables(name, file.path(out,file), file.path(ref,file), keys, measures, atol = 2e-10,
                 rtol = 5e-10, thresholds = thresholds)
}
groups <- c("panel","model","chrom_split","dna_split","method","width","reference")
compare_rounded("20g_libraries","history_frag_libraries.tsv.gz",c(groups,"sample"),c("high","low","value"))
compare_rounded("20g_fits","history_frag.tsv.gz",c(groups,"assay"),
                c("delta","se","df","lo","hi","p","wt","mut","min_pair","max_pair","p_perm"),
                list(delta=0,lo=0,hi=0,p=.05,p_perm=.05))
compare_rounded("20h_points","ac_age_points.tsv",c("name","sample"),c("a","b","c","d","value","centered"))
compare_rounded("20h_intervals","ac_age_plot.tsv",c("name","stage"),c("delta","lo","hi","se","df","p_perm"),
                list(delta=0,lo=0,hi=0,p_perm=.05))
# The original plot clipped the end of one interval at +.58. Preserve
# the numerical extent of that clipping and require all revised limits to fit.
drawn <- fread(file.path(out,"ac_age_plot.tsv"))
drawn[, extent_beyond_original := pmax(hi - .58, -.75 - lo, 0)]
print(drawn[extent_beyond_original > 0])
stopifnot(all(drawn$lo >= -.75 & drawn$hi <= .68))
fwrite(drawn,"verification/chromatin/20h_axis.tsv",sep="\t")
