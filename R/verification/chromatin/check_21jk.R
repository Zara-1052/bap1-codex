# Rscript verification/chromatin/check_21jk.R from research/R
# Same tolerances as check_21i.R. All four splits must enter every
# displayed sensitivity range. Multiplying Q² by 100 rescales the bound.
source("verification/chromatin/compare_tables.R")
out <- "21_variant/tables"
ref <- "../investigations/asymmetry/results"
keys <- c("arm_kb","chip","dna","model","mark","target")
a <- fread(file.path(out,"histone_sensitivity.tsv.gz"))
b <- fread(file.path(ref,"histone_sensitivity.tsv.gz"))
slopes <- c("first_sign","last_sign")
fields <- c("baseline","full","first","first_low","first_high","last","last_low","last_high")
compare_tables("21j_k36",a[,!slopes,with=FALSE],b[,!slopes,with=FALSE],c("case",keys),fields,1e-8,1e-7,
               thresholds=list(first=0,last=0))
columns <- c(keys,"case",slopes)
compare_tables("21j_k36_slopes",a[,..columns],b[,..columns],c(keys,"case"),slopes,5e-7)
base <- fread(file.path(out,"grid_prediction.tsv.gz"))
primary <- a[case=="primary"]
shared <- base[primary,on=keys,nomatch=0L]
stopifnot(nrow(shared) == nrow(primary))
for (key in c("first","last","full","baseline"))
  stopifnot(all(abs(shared[[key]] - shared[[paste0("i.",key)]]) <= 1e-8 + 1e-7 * abs(shared[[key]])))
agreement <- fread(file.path(ref,"panel.tsv"))[reference=="lineage" & assay %in% c("ub","ac","z","atac"),
                                                .(band,mark=assay,split_r,n)]
compare_tables("21k_agreement",file.path(out,"plot_agreement.tsv"),agreement,c("band","mark"),"split_r",1e-8)
arms <- fread(file.path(ref,"balanced.tsv"))[selector=="ub" & model=="baseline_DNA",
          .(observed=mean(effect),low=min(effect),high=max(effect),n=.N),by=.(band,outcome)]
stopifnot(all(arms$n==4L))
compare_tables("21k_arms",file.path(out,"plot_arms.tsv"),arms[,!"n"],c("band","outcome"),
               c("observed","low","high"),5e-7)
grid <- fread(file.path(ref,"grid_prediction.tsv.gz"))[model=="adjusted" & mark %in% c("ub","ac","z","atac") &
          target %in% c("mc","hmc","sum"),.(observed=mean(last)*100,low=min(last)*100,high=max(last)*100,n=.N),
          by=.(arm_kb,mark,target)]
stopifnot(all(grid$n==4L))
compare_tables("21k_grid",file.path(out,"plot_grid.tsv"),grid[,!"n"],c("arm_kb","mark","target"),
               c("observed","low","high"),1e-6,1e-7)
