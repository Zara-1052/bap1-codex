# Check all selected per-animal values, signs, complete separations and
# t statistics. Allow accumulated rounding in chromosome means and the
# variance division of the pooled t test, with every group ID fixed.
source("verification/contacts/trans_checks.R")
source("39_trans/saddle_inputs.R")
effects <- fread(file.path(folder,"animal_effects.tsv"))
base <- file.path(root,"dev_comparison/results/replicate_validation")
tests <- list()
for (file in c("P13_100kb","adult_100kb","adult_25kb")) {
    x <- fread(file.path(base,paste0("rep_saddle_",file,"_corner10.tsv")))
    d <- effects[paste0(timepoint,"_",res_kb,"kb")==file]
    tests[[file]] <- check_columns(d,x,file,c("mark","regime","partition"),exact=c("res_kb","corner_pct"),
                                    tolerance=1e-10,relative=1e-10)
    tests[[paste(file,"decisions")]] <- check_columns(d[,.(positive=log2_KO_over_WT>0,
                     below=p<.05)],x[d,on=.(mark,regime,partition),.(positive=log2_KO_over_WT>0,below=p<.05)],
                     paste(file,"direction and nominal decisions"))
}
write_comparisons(tests,"39t89.tsv")
