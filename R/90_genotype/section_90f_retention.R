# 90_genotype/section_90f_retention.R
# Is depletion stronger than the variability in similarly measured regions?
# Unit  one DNA pool or Hi-C replicate relative to age-matched controls
# Inputs  raw estimates from 90a and 90c–e including their null loci
# Outputs  90_genotype/tables/{retention,calibration,reference_sets}.tsv and
#          all_retention.tsv.gz with the fitted inputs and exclusions
# Working directory  research/R. Rscript 90_genotype/section_90f_retention.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("90_genotype/pool_scenarios.R")
out <- "90_genotype/tables"
read_counts <- function(f) fread(file.path(out,paste0(f,"_counts.tsv.gz")))
maps <- read_counts("hic")
cpg <- read_counts("evoc")
deep <- read_counts("em_deep")
pilot <- read_counts("pilot")
maps[,assay:="HiC"]
cpg[,assay:="evoC_CG"]
deep[,assay:="deep_EMseq_CH_features"]
counts <- rbindlist(list(cpg,maps,deep,pilot),fill=TRUE)
counts[assay!="HiC",eligible:=TRUE]
key <- c("assay","stage","library","locus")
stopifnot(!anyDuplicated(counts,by=key))

# 90f.1  Compare one pool with the other control libraries -----------------
# Sum the core depths of the controls before dividing by their combined
# flank depth. Each control is omitted from its own reference.
example <- counts[assay=="evoC_CG" & locus=="Bap1" & stage=="adult"]
focus <- "evoC-Bap1-mut-F-B2"
own <- example[library==focus]
control <- example[condition=="control" & library!=focus]
print(example[,.(library,condition,core,flank,core_cpg_rows)])
ratio <- (own$core/own$flank)/(sum(control$core)/sum(control$flank))
cat(focus,"retention",ratio,"\n")

libraries <- unique(counts[,.(assay,stage,library,condition)])
controls <- libraries[condition=="control",.(assay,stage,reference=library)]
ref_sets <- merge(libraries,controls,by=c("assay","stage"),allow.cartesian=TRUE)[library!=reference]
write_precise(ref_sets,file.path(out,"reference_sets.tsv"))
counts[,ctrl:=condition=="control"]
counts[,`:=`(ref_core=sum(core[ctrl])-ctrl*core,ref_flank=sum(flank[ctrl])-ctrl*flank),
       by=.(assay,stage,locus)]
counts[,estimable:=eligible & pmin(core,flank,ref_core,ref_flank)>0]
print(counts[estimable==FALSE, .N,by=.(assay,stage,eligible,locus=="Bap1")])
counts[estimable==TRUE,`:=`(logret=log((core/flank)/(ref_core/ref_flank)),
                             V=1/core+1/flank+1/ref_core+1/ref_flank)]
stopifnot(abs(exp(counts[assay=="evoC_CG" & locus=="Bap1" & library==focus,logret])-ratio)<1e-14)

# 90f.2  Use null loci to calibrate the sampling variance ------------------
# One fragment can cover many CpGs. V alone would treat these as
# independent. Center nulls by each library's own median. Fit squared
# deviations on V across the stage and assay, truncating the intercept at
# zero only after the fit. Bap1 itself receives no median correction.
nulls <- counts[locus!="Bap1" & estimable==TRUE]
nulls[,med:=median(logret),by=.(assay,stage,library)]
nulls[,`:=`(centered=logret-med,z2=(logret-med)^2)]
quantiles <- nulls[,.(null_median_log=med[1],null_q025=quantile(centered,.025,names=FALSE),
                    null_q975=quantile(centered,.975,names=FALSE)),by=.(assay,stage,library)]
model <- lm(z2~V,data=nulls[assay=="evoC_CG" & stage=="adult"])
print(coef(model))
calibration <- nulls[,{
    fit <- lm(z2~V)
    intercept <- unname(coef(fit)[1])
    list(null_loci=uniqueN(locus),observations=.N,phi=unname(coef(fit)[2]),
         unconstrained=intercept,tau=sqrt(max(intercept,0)))
},by=.(assay,stage)]
print(calibration)
if (any(calibration$phi<=0)) {print(calibration[phi<=0]);stop("Non-positive variance slope")}
counts[nulls,on=key,`:=`(null_median=i.med,centered=i.centered,z2=i.z2)]
write_precise(counts,file.path(out,"all_retention.tsv.gz"))
write_precise(calibration,file.path(out,"calibration.tsv"))

# 90f.3  Estimate Bap1 retention and equal-input scenarios -----------------
# Include zero observations in the group ratio. A library with zero core
# depth has no log interval and will appear as sparse at assembly.
target <- counts[locus=="Bap1"]
target[,pooled_labelled_mut_retention:=(sum(core[!ctrl])/sum(flank[!ctrl]))/
            (sum(core[ctrl])/sum(flank[ctrl])),by=.(assay,stage)]
rates <- merge(target,calibration,by=c("assay","stage"),all.x=TRUE)
rates <- merge(rates,quantiles,by=c("assay","stage","library"),all.x=TRUE)
rates[,`:=`(label=condition,retention=exp(logret),se_log=sqrt(phi*V+tau^2))]
rates[,`:=`(ret_lo=retention*exp(-1.96*se_log),ret_hi=retention*exp(1.96*se_log))]
rates[estimable==TRUE,scenarios_not_excluded:=mapply(scenario_set,retention,se_log,pooled_labelled_mut_retention)]
rates[estimable==TRUE,scenarios_excluded:=mapply(scenario_set,retention,se_log,pooled_labelled_mut_retention,FALSE)]
# 90f.4  Distinguish the six- and seven-scenario files ---------------------
# The older menu can be inferred from the complete lists of included and
# excluded values. Keep the original per-assay menu and the final menu.
rates[,initial_six:=assay %in% c("evoC_CG","HiC")]
rates[estimable==TRUE,original_compatible:=mapply(scenario_set,retention,se_log,
                 pooled_labelled_mut_retention,TRUE,initial_six)]
rates[estimable==TRUE,original_excluded:=mapply(scenario_set,retention,se_log,
                 pooled_labelled_mut_retention,FALSE,initial_six)]
changed <- rates[original_compatible!=scenarios_not_excluded,
                 .(stage,library,original_compatible,scenarios_not_excluded)]
print(changed)
write_precise(changed,file.path(out,"scenario_updates.tsv"))
print(rates[,.(assay,stage,library,label,core,flank,retention,ret_lo,ret_hi)])
write_precise(rates,file.path(out,"retention.tsv"))
cat("Saved",nrow(rates),"Bap1 estimates and",nrow(nulls),"calibration rows in",out,"\n")
