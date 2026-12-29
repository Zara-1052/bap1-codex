# Rscript verification/contacts/check_90f.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna/results"
out <- "90_genotype/tables"
actual <- fread(file.path(out,"retention.tsv"),na.strings="NA")
measurements <- fread(file.path(out,"all_retention.tsv.gz"))
checks <- list()
key <- c("assay","stage","library")
# Four significant digits were written from float columns only. evoC
# coverage integers kept all digits. Every scenario decision must agree.
for (f in c("evoc/evoc_retention.tsv","hic/hic_retention.tsv","em_wgbs/em_wgbs_retention.tsv")) {
    b <- fread(file.path(study,f))
    a <- actual[assay %in% b$assay & estimable==TRUE]
    a[,`:=`(scenarios_not_excluded=original_compatible,scenarios_excluded=original_excluded)]
    fields <- names(b)[vapply(b,is.numeric,TRUE)]
    if (startsWith(f,"evoc")) fields <- setdiff(fields,c("core","flank","ref_core","ref_flank","core_cpg_rows"))
    for (v in fields) set(a,j=v,value=as.numeric(sprintf("%.4g",a[[v]])))
    checks[[f]] <- check_columns(a,b,f,keys=key)
}
# Reconstruct unrounded estimates independently from archived window-level
# data with explicit leave-one-out subsets and a covariance slope. Tolerance
# 1e-11 absolute + 1e-12 relative for log, summation, QR vs centered moments.
files <- c("evoc/evoc_counts.tsv.gz","hic/hic_counts.tsv.gz","em_wgbs/em_deep_counts.tsv.gz","em_wgbs/pilot_counts.tsv.gz")
raw <- rbindlist(lapply(seq_along(files),function(i) {
    d <- fread(file.path(study,files[i]))
    if (i!=4L) d[,assay:=c("evoC_CG","HiC","deep_EMseq_CH_features")[i]]
    if (i==2L) d[,eligible:=all(core_bins_nonzero==3 & flank_bins_nonzero==20) | locus[1]=="Bap1",by=.(stage,locus)]
    else d[,eligible:=TRUE]
    d
}),fill=TRUE)
raw[,`:=`(ref_core=as.numeric(NA),ref_flank=as.numeric(NA))]
for (i in unique(raw$library)) {
    d <- raw[library!=i & condition=="control",.(C=sum(core),F=sum(flank)),by=.(assay,stage,locus)]
    joined <- d[raw[library==i],on=c("assay","stage","locus")]
    raw[library==i,`:=`(ref_core=joined$C,ref_flank=joined$F)]
}
raw[,estimable:=eligible & core>0 & flank>0 & ref_core>0 & ref_flank>0]
raw[estimable==TRUE,`:=`(logret=log(core)-log(flank)-log(ref_core)+log(ref_flank),
                        V=1/core+1/flank+1/ref_core+1/ref_flank)]
null <- raw[locus!="Bap1" & estimable==TRUE]
null[,centered:=logret-median(logret),by=.(assay,stage,library)]
null[,z2:=centered^2]
fit <- null[,{
    slope <- cov(z2,V)/var(V)
    list(null_loci=uniqueN(locus),observations=.N,phi=slope,unconstrained=mean(z2)-slope*mean(V))
},by=.(assay,stage)]
fit[,tau:=sqrt(pmax(0,unconstrained))]
checks$inputs <- check_columns(measurements,raw,"raw null inputs",keys=c(key,"locus"),
     fields=c("ref_core","ref_flank","eligible","estimable","logret","V"),tolerance=1e-11,relative=1e-12)
checks$centering <- check_columns(measurements[locus!="Bap1" & estimable==TRUE],null,
    "centered nulls",keys=c(key,"locus"),fields=c("centered","z2"),tolerance=1e-11,relative=1e-12)
checks$fit <- check_columns(fread(file.path(out,"calibration.tsv")),fit,"covariance fit",
    keys=c("assay","stage"),tolerance=1e-11,relative=1e-12,exact=c("null_loci","observations"))
ref <- merge(raw[locus=="Bap1"],fit,by=c("assay","stage"))
ref[,`:=`(retention=exp(logret),se_log=sqrt(phi*V+tau^2))]
ref[,`:=`(ret_lo=exp(logret-1.96*se_log),ret_hi=exp(logret+1.96*se_log))]
checks$estimates <- check_columns(actual,ref,"continuous estimates",keys=key,
    fields=c("retention","se_log","ret_lo","ret_hi"),tolerance=1e-11,relative=1e-12)
write_comparisons(checks,"90f.tsv")
