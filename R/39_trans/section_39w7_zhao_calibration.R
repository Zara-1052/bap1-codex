# 39_trans/section_39w7_zhao_calibration.R
# Is the observed within-age slope as steep as the proposed dilution process requires?
# Unit  six animals of one age with genotype in the regression
# Inputs  39w3 ten-digit library ratios, 39w6 original library quality
# Outputs  tables/zhao/{quality_ols,tf_slopes,calibrated_development,
#          regression_inputs,tf_slope_intervals}.tsv
# Working directory  research/R. Rscript 39_trans/section_39w7_zhao_calibration.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "39_trans/tables/zhao"
values <- fread(file.path(out,"library_values_10g.tsv"))
quality <- fread(file.path(out,"library_quality.tsv"))
fractions <- c("tf_masked_over_total","tf_all_autosomal")
measures <- c("bal_enh_pref","bal_gene_pref")
stages <- c("P13","adult")

# 39w7.1  Fit one library-level response per mouse
# The Spearman coefficient and the regression describe different
# comparisons. Only the latter adjusts for genotype within an age.
model <- lm(log2(pref_enh)~I(geno=="mut")+trans_frac,data=quality[age=="P13"])
print(summary(model))
initial <- quality[,{
    fit <- lm(log2(pref_enh)~I(geno=="mut")+trans_frac)
    list(rho=cor(trans_frac,pref_enh,method="spearman"),genotype=coef(fit)[2],
         genotype_pct=100*(2^coef(fit)[2]-1),slope=coef(fit)[3],df=df.residual(fit))
},by=age]
print(initial)
write_precise(initial,file.path(out,"quality_ols.tsv"))

# 39w7.2  Compare to the slope of the original share model
# At the geometric mean preference p and mean fraction t that slope
# is -(p-1)/(t*p*log(2)). Keep the observed effect and uncertainty too.
records <- predictions <- intervals <- list()
for (key in fractions) for (stage in stages) for (field in measures) {
    d <- values[age==stage,.(library,mutant=as.integer(genotype=="mut"),
                          fraction=get(key),y=log2(get(field)))]
    fit <- lm(y~mutant+fraction,data=d)
    stopifnot(fit$rank==3L,df.residual(fit)==3L)
    slope <- unname(coef(fit)["fraction"])
    se <- sqrt(vcov(fit)["fraction","fraction"])
    half <- qt(.975,df.residual(fit))*se
    p <- 2^mean(d$y)
    predicted <- -(p-1)/(mean(d$fraction)*p*log(2))
    id <- data.table(tf=key,age=stage,panel=field)
    label <- paste(key,stage,field)
    records[[label]] <- cbind(id,data.table(slope_observed=slope,slope_full_dilution=predicted,
              ratio=slope/predicted,geno_coef_pct=100*(2^coef(fit)[2]-1)))
    intervals[[label]] <- cbind(id,data.table(slope,se,lo=slope-half,hi=slope+half,df=df.residual(fit)))
    predictions[[label]] <- cbind(id,d,predicted=fitted(fit),residual=residuals(fit))
}
slopes <- rbindlist(records)
bounds <- rbindlist(intervals)
print(bounds)
write_precise(slopes,file.path(out,"tf_slopes.tsv"))
write_precise(slopes,file.path(out,"tf_slopes_5g.tsv"),digits=5L)
write_precise(bounds,file.path(out,"tf_slope_intervals.tsv"))
write_precise(rbindlist(predictions),file.path(out,"regression_inputs.tsv"))

# 39w7.3  The first calibration read back a five-digit slope file
# Move the P13 scores to the corresponding adult genotype's mean fraction.
# This extrapolates beyond the observed P13 range. A slope is not an
# independent calibration standard for a library.
saved <- fread(file.path(out,"tf_slopes_5g.tsv"))
calibration <- list()
for (key in fractions) for (field in measures) for (stage in stages) {
    b <- saved[tf==key & panel==field & age==stage,slope_observed]
    summary <- data.table(tf=key,panel=field,slope_from=stage,slope=b)
    for (group in c("ctrl","mut")) {
        a <- values[genotype==group & age=="adult"]
        p <- values[genotype==group & age=="P13"]
        adjusted <- log2(p[[field]])+b*(mean(a[[key]])-p[[key]])
        effect <- 100*(2^(mean(log2(a[[field]]))-mean(adjusted))-1)
        summary[,(paste0(group,"_change_pct")):=effect]
    }
    calibration[[length(calibration)+1L]] <- summary
}
print(rbindlist(calibration))
write_precise(rbindlist(calibration),file.path(out,"calibrated_development.tsv"))
cat("Saved slopes, model inputs and the first calibration in",out,"\n")
