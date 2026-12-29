# Rscript verification/external/check_42eg.R
# Same thresholds as 41g–j for export rounding and t interval solvers.
source("verification/external/estimates.R")
tables <- "42_lineage/tables"
reference <- "../investigations/lineage/results"
keys <- list(chromatin_libraries = c("subset","ref_type","track"),
             chromatin_effects = c("subset","numerator","denominator","method","mark","age"),
             evoc_libraries = c("subset","ref_type","sample_id","zone"),
             evoc_effects = c("subset","zone","first","second","mark","age"),
             distance_check_effects = c("mask","first","second","mark","age"),
             distance_check_atac = c("mask","train","test"))
checks <- list()
for (tag in names(keys)) {
  file <- paste0(tag, if (tag == "distance_check_atac") ".tsv" else ".tsv.gz")
  checks[[tag]] <- compare_estimates(file.path(tables,file),file.path(reference,file),tag,keys[[tag]],
    c(effect_fields,"mean","distal_background","rank","mc","hmc","sum","spatial_hmc","low","high","test_atac"),
    atol = 2e-10, rtol = if (startsWith(tag,"distance_check")) 1e-11 else 5.1e-10)
}
# Confirm that repeating the primary filter independently in 42g gives the
# exact same H3K27ac contrasts used for the state figure.
base <- subset(read_tsv(file.path(tables,"chromatin_effects.tsv.gz")),
               mark == "ac" & subset == "primary" & method == "ratio")
check <- subset(read_tsv(file.path(tables,"distance_check_effects.tsv.gz")),
                mark == "ac" & mask == "primary")
both <- merge(check,base,by.x=c("first","second","age"),by.y=c("numerator","denominator","age"))
stopifnot(nrow(both) == nrow(check), all(both$delta.x == both$delta.y))
save_comparison(do.call(rbind,checks),"verification/external/42eg.tsv")
