# 39_trans/section_39w6_zhao_dilution.R
# Could additional random contacts in P13 maps account for the age effect?
# Unit  a mouse or a genotype-specific geometric mean, depending on the scenario
# Inputs  39w3 library ratios at the two audits' ten-digit transfer precision
# Outputs  tables/zhao/{library_quality,group_means,initial_dilution,dilution,
#          mouse_dilution,within_p13}.tsv
# Working directory  research/R. Rscript 39_trans/section_39w6_zhao_dilution.R
# Exploratory assumptions only. No random-ligation fraction was measured.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "39_trans/tables/zhao"
values <- fread(file.path(out,"library_values_10g.tsv"))
panel <- fread(file.path(out,"library_quantities_10g.tsv"),na.strings="NA")
denominators <- c("tf_all_autosomal","tf_masked","tf_masked_over_total")
measures <- c("bal_enh_pref","bal_gene_pref")
geometric <- function(v) exp(mean(log(v)))

# 39w6.1  The original illustration used a single fraction per age and genotype
# Divide masked autosomal trans counts by the entire library depth. Use
# the mean fraction but the geometric mean of the balanced preference.
original <- panel[mask=="merged" & omit=="none" & !grepl("_ds_",library)]
quality <- original[panel=="enhxenh" & kind=="raw",.(library,valid_trans_raw=valid_trans,total)]
quality[,trans_frac := valid_trans_raw/total]
for (name in c("enh","gene")) {
    d <- original[panel==paste0(name,"x",name) & kind=="bal"]
    quality[,(paste0("pref_",name)) := d[quality,on="library",preference]]
}
quality[,age := sub("_.*","",library)]
quality[,geno := sub("_M.*","",sub("^[^_]+_","",library))]
averages <- quality[,.(trans_frac=mean(trans_frac),pref_enh=mean(pref_enh),pref_gene=mean(pref_gene)),
                    by=.(age,geno)]
print(averages)
write_precise(quality,file.path(out,"library_quality.tsv"))
write_precise(averages,file.path(out,"group_means.tsv"))
initial <- list()
for (group in c("ctrl","mut")) for (field in c("pref_enh","pref_gene")) {
    early <- quality[geno==group & age=="P13"]
    adult <- quality[geno==group & age=="adult"]
    t0 <- mean(adult$trans_frac)
    t <- mean(early$trans_frac)
    p13 <- geometric(early[[field]])
    late <- geometric(adult[[field]])
    share <- 1-t0/t
    adjusted <- 1+(p13-1)/(1-share)
    initial[[paste(group,field)]] <- data.table(group,field,t0,t,p13,late,share,adjusted,
            observed=100*(late/p13-1),scenario=100*(late/adjusted-1))
}
print(rbindlist(initial))
write_precise(rbindlist(initial),file.path(out,"initial_dilution.tsv"))

# 39w6.2  A second calculation asks which quantity stays constant
# In the first rule, real trans stays fixed as a share of ALL contacts.
# If the extra trans were added on top, the real share instead has to
# satisfy (t - t*s)/(1 - t*s) = t0. Solve for s separately per mouse.
# Share and odds here label the two scenarios in the independent review.
rows <- list()
for (key in denominators) for (field in measures) for (group in c("ctrl","mut")) {
    a <- values[genotype==group & age=="adult"]
    p <- values[genotype==group & age=="P13"]
    t0 <- mean(a[[key]])
    t <- p[[key]]
    observed <- p[[field]]
    for (rule in c("share","odds")) {
        s <- if (rule=="share") 1-t0/t else (t-t0)/(t*(1-t0))
        preference <- (observed-s)/(1-s)
        real_fraction <- (t-t*s)/(1-t*s)
        if (rule=="odds") stopifnot(max(abs(real_fraction-t0))<1e-14)
        rows[[length(rows)+1L]] <- data.table(tf=key,panel=field,genotype=group,s_version=rule,
              library=p$library,t0,t,s,real_fraction,observed,preference,adult=geometric(a[[field]]))
    }
}
individual <- rbindlist(rows)
write_precise(individual,file.path(out,"mouse_dilution.tsv"))
summary <- individual[,.(s_mean=mean(s),change_observed_pct=100*(adult[1]/geometric(observed)-1),
              change_scenario_pct=100*(adult[1]/geometric(preference)-1)),by=.(tf,panel,genotype,s_version)]
wide <- dcast(summary,tf+s_version+panel~genotype,value.var=c("s_mean","change_observed_pct","change_scenario_pct"))
setnames(wide,sub("^(.*)_(ctrl|mut)$","\\2_\\1",names(wide)))
print(wide[panel=="bal_enh_pref"])
write_precise(wide,file.path(out,"dilution.tsv"))

# 39w6.3  Compare within genotype at P13
# Centering six observations within two genotypes removes two means.
# Fitting one slope then leaves three residual degrees of freedom.
early <- values[age=="P13"]
within <- list()
for (key in denominators) {
    d <- early[,.(x=get(key)-mean(get(key)),y=log2(bal_enh_pref)-mean(log2(bal_enh_pref))),by=genotype]
    within[[key]] <- data.table(tf=key,slope=sum(d$x*d$y)/sum(d$x^2),r=cor(d$x,d$y),
                       n=nrow(d),residual_df=nrow(d)-uniqueN(d$genotype)-1L)
}
print(rbindlist(within))
write_precise(rbindlist(within),file.path(out,"within_p13.tsv"))
cat("Saved the two dilution rules, three denominators and individual P13 values in",out,"\n")
