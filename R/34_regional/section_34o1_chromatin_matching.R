# 34_regional/section_34o1_chromatin_matching.R
# Do equally accessible and similarly marked regions show distinct DNA responses?
# Unit  a 25 kb bin within a defined fifth of the other change
# Inputs  34d library measurements, 34f regional means and sample labels
# Outputs  34_regional/tables/balance_{checks,splits}.tsv.gz, balance_{weights,fits}.rds,
#          balance_convergence.tsv and balance_saturation.tsv.gz
# Working directory  research/R. Rscript 34_regional/section_34o1_chromatin_matching.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/overlap_weights.R")
out <- "34_regional/tables"
d <- regional_bins(out)
raw <- control_profiles(d, out)
modes <- c("sequence","baseline","plus_changes")
metrics <- c(unname(adult_dna),"adult_ctrl","P13_ctrl","adult_ub_baseline",k36_change,
    "adult_ac_response","adult_atac_response","adult_me3_response","P12_hmc_response",
    "P12_total_response","adult_total_batch1","adult_total_batch2","adult_fraction_batch1","adult_fraction_batch2")

# 34o1.1  Compare high and low H2AK119ub change in the lowest PC1 fifth ---
# One held-out Hi-C pair and one held-out H2AK119ub half supply a second
# estimate of the selecting effects. The 'baseline' model uses independent
# controls for adult PC1 and H2AK119ub and other control mark levels.
first <- selection_split(d, held_pc = 1L, held_u = 1L)
example <- fit_split(d, raw, first, subject = "U", band = 1L, pc = 1L, u = 1L, mode = "baseline")
print(example$checks[order(-abs(before))][1:6, .(feature,before,after)])
print(example$weights[, .(bins = .N, high_mass = sum(high), low_mass = sum(low)), by = assigned_high])
# Inspect the bin receiving most mass in the high group.
i <- example$weights[which.max(high), row]
print(cbind(d[i, .(chrom,start,end,ncg,adult_total_response)], first[i]))

# 34o1.2  Rotate the withheld samples and compare all four corners --------
# The sequence design includes coverage and the other change. Baseline
# adds control marks and interactions. The third variant further balances
# adult mark responses, which could themselves follow the mutation.
splits <- list()
for (pc in 1:3) for (u in 1:2) {
    splits[[paste(pc,u)]] <- selection_split(d, pc, u)
}
weights <- fits <- checks <- estimates <- convergence <- saturated <- list()
for (subject in c("U","P")) for (band in c(1L,5L)) for (mode in modes) {
    key <- paste(subject,band,mode,sep = "_")
    current <- list()
    for (pc in 1:3) for (u in 1:2) {
        label <- paste(pc,u)
        fit <- fit_split(d,raw,splits[[label]],subject,band,pc,u,mode)
        current[[label]] <- fit
        specification <- data.table(subject,band,held_pc = pc,held_u = u,mode)
        id <- paste(key,label)
        w <- fit$weights
        checks[[id]] <- cbind(specification,fit$checks)
        convergence[[id]] <- cbind(specification,iterations = fit$iterations,
              deviance_change = fit$deviance_change, rank = length(fit$beta), max_imbalance = max(abs(fit$checks$after)))
        # Measure held-out separation with exactly the same weights as DNA.
        values <- as.matrix(cbind(fit$selected,d[w$row, ..metrics]))
        a <- w$high
        b <- w$low
        estimates[[id]] <- cbind(specification, data.table(metric = colnames(values),
            n_high = sum(w$assigned_high), n_low = sum(!w$assigned_high),
            effective_high = 1/sum(a^2), effective_low = 1/sum(b^2),
            max_weight_high = max(a), max_weight_low = max(b),
            mean_high = as.vector(crossprod(a,values)), mean_low = as.vector(crossprod(b,values)),
            contrast = as.vector(crossprod(a - b,values))))
        tiny <- w[assigned_high == TRUE & high == 0 & high_tail > 0]
        if (nrow(tiny)) saturated[[id]] <- cbind(specification,d[tiny$row, .(chrom,start,end)],tiny)
    }
    fits[[key]] <- current
    weights[[key]] <- average_weights(current,nrow(d))
    cat(key,"six splits complete\n")
}
saveRDS(list(keys = d[, .(chrom,start,end)], splits = splits, fits = fits), file.path(out,"balance_fits.rds"))
saveRDS(weights,file.path(out,"balance_weights.rds"))
write_precise(rbindlist(estimates),file.path(out,"balance_splits.tsv.gz"))
write_precise(rbindlist(checks),file.path(out,"balance_checks.tsv.gz"))
write_precise(rbindlist(convergence),file.path(out,"balance_convergence.tsv"))
write_precise(rbindlist(saturated),file.path(out,"balance_saturation.tsv.gz"))
cat("Saved sample splits, effective support, fits and normalized overlap weights in",out,"\n")
