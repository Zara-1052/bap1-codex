# 39_trans/section_39w8_zhao_scenarios.R
# Does either proposed adjustment distinguish age trends in controls and mutants?
# Unit  one adjusted or unchanged score per mouse, then four independent groups
# Inputs  39w3 ten-digit measurements, 39w6 mouse adjustments, 39w7 full-precision slopes
# Outputs  tables/zhao/{scenario_values,scenario_interactions}.tsv
# Working directory  research/R. Rscript 39_trans/section_39w8_zhao_scenarios.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("39_trans/zhao_effects.R")
out <- "39_trans/tables/zhao"
values <- fread(file.path(out,"library_values_10g.tsv"))
dilution <- fread(file.path(out,"mouse_dilution.tsv"))
slopes <- fread(file.path(out,"tf_slope_intervals.tsv"))
scenarios <- c("observed","share","odds","calib_P13_slope","calib_adult_slope")

# 39w8.1  Construct one four-group response at a time
# Adults retain their observed preference. The slope analysis used the
# unrounded within-age regression coefficient for these intervals.
adjust_scores <- function(data,key,field,method) {
    observations <- data[,.(library,age,genotype,fraction=get(key),measured=get(field))]
    observations[,y := log2(measured)]
    if (method %in% c("share","odds")) {
        adjusted <- dilution[tf==key & panel==field & s_version==method]
        idx <- match(adjusted$library,observations$library)
        stopifnot(all(observations$age[idx]=="P13"),length(idx)==6L)
        observations[idx,y:=log2(adjusted$preference)]
    }
    if (startsWith(method,"calib")) {
        stage <- strsplit(method,"_",fixed=TRUE)[[1]][2]
        b <- slopes[tf==key & panel==field & age==stage,slope]
        observations[,reference := mean(fraction[age=="adult"]),by=genotype]
        observations[age=="P13",y:=y+b*(reference-fraction)]
    }
    observations
}
print(adjust_scores(values,"tf_all_autosomal","bal_enh_pref","odds"))

# 39w8.2  Report the ratio of changes, not a test of equivalence
# The interaction is adult mutant minus adult control, less the same
# contrast at P13 on the log2 scale. The Welch interval treats the
# scenario adjustments as fixed. It does not propagate slope uncertainty.
inputs <- results <- list()
for (key in unique(slopes$tf)) for (field in unique(slopes$panel)) for (method in scenarios) {
    d <- adjust_scores(values,key,field,method)
    g <- zhao_groups(d$y,d$library)
    a <- zhao_welch(g[c(1,3)],c(-1,1))
    b <- zhao_welch(g[c(2,4)],c(-1,1))
    delta <- zhao_welch(g,c(1,-1,-1,1))
    early <- zhao_welch(g[1:2],c(-1,1))
    id <- data.table(tf=key,panel=field,scenario=method)
    inputs[[length(inputs)+1L]] <- cbind(id,d)
    results[[length(results)+1L]] <- cbind(id,data.table(
        ctrl_dev_pct=a$pct,ctrl_lo=a$pct_lo,ctrl_hi=a$pct_hi,
        mut_dev_pct=b$pct,mut_lo=b$pct_lo,mut_hi=b$pct_hi,
        interaction_pct=delta$pct,int_lo=delta$pct_lo,int_hi=delta$pct_hi,int_df=delta$df,
        P13_geno_pct=early$pct,P13_geno_lo=early$pct_lo,P13_geno_hi=early$pct_hi))
}
estimates <- rbindlist(results)
print(estimates[panel=="bal_enh_pref",.(tf,scenario,ctrl_dev_pct,mut_dev_pct,interaction_pct,int_lo,int_hi)])
write_precise(rbindlist(inputs,fill=TRUE),file.path(out,"scenario_values.tsv"))
write_precise(estimates,file.path(out,"scenario_interactions.tsv"))
cat("Saved adjusted mouse scores and scenario contrasts in",out,"\n")
