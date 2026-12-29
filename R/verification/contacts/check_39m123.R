# Compare staged targets, each selected interval and all 24 null summaries.
# Individual historical random placements were not saved.
source("verification/contacts/synthesis_contact_checks.R")
source("31_panels/panel_intervals.R")
root <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs/261220_loops_2E/beds")
data <- readRDS(file.path(output,"spatial_inputs.rds"))
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
tests <- list()
for (name in names(data$queries)) {
    archived <- unmasked(read_autosomes(file.path(root,paste0(name,".bed"))),mask)[order(chrom,start,end)]
    tests[[name]] <- check_columns(data$queries[[name]],archived,name)
    draws <- readRDS(file.path(output,"spatial_draws",paste0(name,".rds")))
    stopifnot(nrow(draws$draws) == 10000L,length(draws$examples) == 24L)
}
for (label in c("up","down","invariant")) {
    name <- paste0("loops_",label)
    data_set <- data$targets[[paste0("lab_",name)]]
    prior <- unmasked(read_autosomes(file.path(root,paste0(name,".bed"))),mask)
    tests[[name]] <- check_columns(data_set,prior,name,bed_key)
    arm <- data$arms$lab
    actual <- arm[which(arm[[label]]), ..bed_key]
    tests[[label]] <- check_columns(actual,read_autosomes(file.path(root,paste0("anchors_",label,".bed"))),
                                    paste(label,"unique arms"),bed_key)
}
lab <- fread(file.path(output,"spatial_labels.tsv"))[version == "lab"]
original <- fread(file.path(review,"data/lab/F2E_spatial.csv"))
tests$spatial <- check_columns(lab,original,"F2E spatial scores",c("QuerySet","TargetSet"),
           tolerance = 1e-12, exact = c("n_query","observed","null_mean","null_sd","z","log2OE_perm","overlap_bp","expected_bp"))
display <- fread(file.path(review,"data/lab/F2E.csv"))[engine == "spatial"]
staged <- lab[,.(query = QuerySet,target = TargetSet,n_query,observed,pct_in_region = 100*observed/n_query,
         log2OE = log2OE_perm,log2OR,z,padj,sig)]
tests$figure <- check_columns(staged,display,"archived 2E display",c("query","target"), fields = names(staged),
               tolerance = 1e-12, exact = c("n_query","observed","log2OE","z"))
# versions.py also cross-checked the printed ratio after rounding its
# denominator to three decimals. Record the earlier absolute-only failure
# next to the original NumPy condition, separate from exact label checks.
unrounded <- fread(file.path(output,"spatial_effects.tsv"))[version == "lab"]
comparison <- merge(lab[, .(QuerySet, TargetSet, null_mean, observed, log2OE_from_printed, log2OE_perm)],
                     unrounded[, .(QuerySet, TargetSet, measured = null_mean, value = log2OE_perm)],
                     by = c("QuerySet", "TargetSet"))
comparison[, absolute := abs(log2OE_from_printed - log2OE_perm)]
comparison[, `:=`(first_check = absolute <= .000051,
                  source_allclose = absolute <= .000051 + 1e-5 * abs(log2OE_perm),
                  exact_display = round(value,4L) == log2OE_perm & round(measured,3L) == null_mean)]
print(comparison[first_check == FALSE])
write_precise(comparison,"verification/contacts/39m3_rounding.tsv")
stopifnot(sum(lab$opposite_sign) == 5L, all(comparison$source_allclose), all(comparison$exact_display))
write_comparisons(tests,"39m123.tsv")
