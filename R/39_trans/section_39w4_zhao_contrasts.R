# 39_trans/section_39w4_zhao_contrasts.R
# Is the mutant difference reproducible across animals, developmental stages and masks?
# Unit  one mouse's log2 contact ratio, grouped by age and genotype
# Inputs  39w3 measured ratios before the ten-digit transfer
# Outputs  39_trans/tables/zhao/{contrasts,leave_one_library_out,chromosome_omission,
#          allocations,independent_contrasts,depth_controls}.tsv
# Working directory  research/R. Rscript 39_trans/section_39w4_zhao_contrasts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("39_trans/zhao_effects.R")
out <- "39_trans/tables/zhao"
values <- fread(file.path(out,"library_quantities.tsv"),na.strings="NA")
data <- fread(file.path(out,"library_values.tsv"))
metrics <- c("preference","uniform","supply","global")
all <- values[!grepl("_ds_",library)]
primary <- all[mask=="merged" & panel=="enhxenh" & kind=="bal"]

# 39w4.1  Start at the three control and three mutant scores at P13
# Treating 350 bins as 350 animals would underestimate the uncertainty.
# The two-sided allocation test enumerates all possible three-vs-three
# partitions, including both assignments of each pair of complements.
scores <- primary[omit=="none"]
groups <- zhao_groups(log2(scores$preference),scores$library)
print(groups)
allocations <- rbindlist(list(P13=allocation_effects(groups[[1]],groups[[2]]),
                         adult=allocation_effects(groups[[3]],groups[[4]])),idcol="age")
print(allocations[extreme==TRUE])
main <- mouse_contrasts(groups)
print(main)
write_precise(allocations,file.path(out,"allocations.tsv"))

# 39w4.2  Change the denominator or the panel separately
# Preference conditions on each bin's number of trans partners by
# chromosome. Uniform enrichment also includes variation in that number.
ratios <- melt(all[omit=="none"],id.vars=c("library","mask","kind","panel"),
               measure.vars=metrics,variable.name="metric",variable.factor=FALSE)
contrasts <- ratios[,mouse_contrasts(zhao_groups(log2(value),library)),by=.(mask,kind,panel,metric)]
write_precise(contrasts,file.path(out,"contrasts.tsv"))
print(contrasts[mask=="merged" & panel=="enhxenh" & metric=="preference" & contrast=="P13 mut vs ctrl"])

# 39w4.3  Omit each animal and each chromosome in turn
# After removing a chromosome, use marginals that omit its partners too.
# The two downsampled controls are paired checks of the same animals.
loo <- rbindlist(lapply(scores$library,function(id) {
    x <- scores[library!=id]
    cbind(data.table(dropped=id),mouse_contrasts(zhao_groups(log2(x$preference),x$library),FALSE))
}))
omissions <- primary[omit!="none",mouse_contrasts(zhao_groups(log2(preference),library)),by=omit]
write_precise(loo,file.path(out,"leave_one_library_out.tsv"))
write_precise(omissions,file.path(out,"chromosome_omission.tsv"))
depth <- values[mask=="merged" & panel=="enhxenh" & omit=="none" & grepl("^adult_ctrl",library)]
depth[,mouse := sub("_ds_to_M1$","",library)]
for (col in c("preference","uniform","supply","valid_trans")) {
    base <- depth[library==mouse]
    idx <- base[depth,on=.(mouse,kind),which=TRUE]
    depth[,(paste0(col,"_pct_change")) := 100*(get(col)/base[[col]][idx]-1)]
}
print(depth[kind=="bal",.(library,preference,preference_pct_change)])
write_precise(depth,file.path(out,"depth_controls.tsv"))

# 39w4.4  Recover the verifier's additional leave-out comparison
# P13 mutant M3 has the higher chrY coverage. Its omission is a sensitivity
# analysis. Sex cannot be separated from age with this design.
fields <- grep("_(pref|uniform)$",names(data),value=TRUE)
verification <- rbindlist(lapply(fields,function(field) {
    y <- mouse_contrasts(zhao_groups(log2(data[[field]]),data$library))
    y[,quantity := field]
    y
}))
without <- loo[dropped=="P13_mut_M3" & contrast=="P13 mut vs ctrl"]
without[,contrast := "P13 mut vs ctrl without P13/mut_M3"]
without[,quantity := "bal_enh_pref"]
without[,gm_before := NA_real_]
without[,gm_after := NA_real_]
verification <- rbindlist(list(verification,without),fill=TRUE)
write_precise(verification,file.path(out,"independent_contrasts.tsv"))
cat("Saved all library and chromosome sensitivities in",out,"\n")
