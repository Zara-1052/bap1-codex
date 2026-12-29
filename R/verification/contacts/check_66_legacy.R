# R_LIBS_USER=/data2/codex/work/retained/noncg/rlib Rscript verification/contacts/check_66_legacy.R
# Compare the frozen inputs, the full printed CH and CA model summaries,
# and the precision and support of both recorded spike-control rates.
# Integer counts, labels, fields printed to stated precision and hashes
# are exact. A 1e-12 tolerance applies to independent fractional sums.
suppressPackageStartupMessages(library(edgeR))
source("verification/contacts/compare.R")
input <- "../investigations/noncg/records/legacy"
tables <- "66_noncg/tables"
evidence <- "verification/contacts"
old <- function(name) file.path(input,name)
sha <- function(file) digest::digest(file=file,algo="sha256")
records <- fread(old("sources.tsv"))
records[,frozen:=vapply(old(archive),sha,"")]
records[,current:=vapply(path,sha,"")]
stopifnot(nrow(records)==21L,all(records$sha256==records$frozen),all(records$sha256==records$current))
fwrite(records,file.path(evidence,"66_legacy_versions.tsv"),sep="\t")
software <- readLines(old("EM_software.txt.source"))
stopifnot("OK: edgeR ( 4.0.16 )" %in% software, "OK: limma ( 3.58.1 )" %in% software,
    as.character(packageVersion("edgeR"))=="4.0.16",as.character(packageVersion("limma"))=="3.58.1")
tests <- list()

# Recover all original pooled ID assignments without filling the earlier
# sheet's missing donor cells from the later workbook.
pools <- fread(old("CG_pooling.csv.source"),colClasses="character")
donors <- fread("01_measurements/tables/deep_EM_evoC.tsv")
library <- fread("38_gene_contacts/tables/libraries.tsv")[stage=="adult"]
columns <- setdiff(names(pools),"sample_id")
stopifnot(setequal(columns,library$sample_id),setequal(columns,donors$sample))
earlier <- rbindlist(lapply(columns,function(id) {
    x <- setNames(pools[[id]],pools$sample_id)
    reported <- strsplit(x[["mice_pooled"]],"-",fixed=TRUE)[[1]]
    present <- donors[sample==id,as.character(tag)]
    assays <- library[sample_id==id]
    if (length(reported)) stopifnot(setequal(reported,present))
    stopifnot(all(assays$sex==x["sex"]),all(assays$condition==x["condition"]),assays$batch==x["batch"])
    data.table(sample=id,batch=as.integer(x["batch"]),reported=length(reported),confirmed=length(present),
       complete=length(reported)==length(present),reported_tags=paste(reported,collapse=","),
       confirmed_tags=paste(present,collapse=","))
}))
stopifnot(sum(earlier$reported)==12L,sum(earlier$confirmed)==24L,all(earlier$complete==(earlier$batch==1L)))
fwrite(earlier,file.path(evidence,"66_legacy_donors.tsv"),sep="\t")

# The shell transcript retained two decimals in percent and full depth.
# Check all 16 summaries against the lab metadata and available counts.
printed <- readLines(old("EM_spikes.txt.source"),warn=FALSE)
record <- grep("^(ctrl|mut)_[FM][12] ",printed,value=TRUE)
prior <- fread(text=paste(record,collapse="\n"),sep=" ",header=FALSE,
    col.names=c("sample_id","p","p_pct","p_depth","p_sites","l","l_pct","l_depth","l_sites"))
stopifnot(nrow(prior)==8L,all(prior$p=="pUC19"),all(prior$l=="lambda"))
pairs <- rbind(prior[,.(sample_id,spike=p,sites=p_sites,coverage=p_depth,printed_pct=p_pct)],
               prior[,.(sample_id,spike=l,sites=l_sites,coverage=l_depth,printed_pct=l_pct)])
new <- fread(file.path(tables,"control_rate_precision.tsv"))
tests$rates <- check_columns(new,pairs,"two-decimal spike transcript",c("sample_id","spike"))
stopifnot(new[spike=="pUC19",all(integer_from_sheet==nearest_from_display)],
          new[spike=="lambda",all(integer_from_sheet==observed)],
          all(new$n_possible>1L))
meta <- readRDS(file.path(tables,"deep_meta_exact.rds"))
summary <- fread(file.path(tables,"control_CpG_recount.tsv"))
stopifnot(all(round(summary$weighted_pct,2)==round(summary$sheet_pct,2)))
# Recheck the old weighted formula on actual CpG records for which both
# percentages and coverage survive. Keep CH explicitly unobserved.
for (i in seq_len(nrow(summary))) {
    calls <- fread(summary$path[i])
    estimate <- weighted.mean(calls$freqC,calls$coverage)
    stopifnot(abs(estimate-summary$weighted_pct[i])<1e-12)
}
missing <- fread(file.path(tables,"control_CH_recount.tsv"))
stopifnot(nrow(missing)==16L,all(!missing$available),all(is.na(missing$weighted_pct)))
print(new[,.(possible_min=min(n_possible),possible_max=max(n_possible),
             nearest_matches=sum(integer_from_sheet==nearest_from_display)),by=spike])

# Every reported summary statistic, including 40 ranked top genes.
# Lambda in the earlier CA release was also named lambda_ch_rate.
model <- file.path(tables,"lab")
results <- list()
for (name in c("CH","CA")) {
    d <- fread(file.path(model,paste0(name,"_differential.tsv.gz")))
    fit <- readRDS(file.path(model,paste0(name,"_model.rds")))
    y <- fit$dispersion
    design <- fit$design
    rate <- design[,"lambda_ch_rate"]
    corr <- cor(cbind(genotype_mut=design[,"genotypemut"],sex_F=1-design[,"sexM"],lambda_ch_rate=rate))
    historical <- trimws(readLines(old(paste0(name,"_summary.txt.source"))))
    inflation <- median(qchisq(1-d$edger_pval,1))/qchisq(.5,1)
    beta <- d$edger_logFC
    required <- c(sprintf("Total genes: %d",nrow(readRDS(file.path(tables,"deep_observations.rds"))$genes)),
        sprintf("Testable genes: %d",nrow(d)),
        sprintf("%s: %.4f (%.2f%%)",rownames(design),rate,100*rate),
        sprintf("genotype vs lambda_ch_rate r = %+.3f",corr[1,3]),
        sprintf("Common dispersion: %.6f (BCV: %.4f)",y$common.dispersion,sqrt(y$common.dispersion)),
        sprintf("Tagwise range: %.6f - %.6f",min(y$tagwise.dispersion),max(y$tagwise.dispersion)),
        sprintf("Tagwise median: %.6f",median(y$tagwise.dispersion)),
        sprintf("Prior df (NB): median %.1f, range %.1f - %.1f",median(y$prior.df),min(y$prior.df),max(y$prior.df)),
        sprintf("Bonferroni < 0.05: %d",sum(d$p_bonferroni<.05)),
        sprintf("FDR < 0.05: %d",sum(d$edger_fdr<.05)),
        sprintf("FDR < 0.10: %d",sum(d$edger_fdr<.10)),
        sprintf("mCH higher in mutant: %d",sum(d$edger_fdr<.05 & beta>0)),
        sprintf("mCH lower in mutant: %d",sum(d$edger_fdr<.05 & beta<0)),
        sprintf("logFC range: %.4f to %.4f",min(beta),max(beta)),
        sprintf("logFC median: %.4f",median(beta)),
        sprintf("logFC IQR: %.4f to %.4f",quantile(beta,.25),quantile(beta,.75)),
        sprintf("lambda_GC: %.3f",inflation))
    top <- head(d[order(edger_pval)],20)
    leaders <- sprintf("%d. %-15s logFC=%+.4f  F=%.1f  p=%.2e  FDR=%.2e",seq_len(20L),
            top$gene_name,top$edger_logFC,top$edger_F,top$edger_pval,top$edger_fdr)
    signatures <- vapply(seq_len(3L),function(i) paste(rownames(corr)[i],
             paste(sprintf("%+.3f",corr[i,]),collapse=" ")), "")
    all <- c(required,signatures,leaders)
    normalize <- function(x) gsub("[[:space:]]+"," ",trimws(x))
    missing <- all[!normalize(all) %in% normalize(historical)]
    if (length(missing)) {print(missing);stop("Different model summary ",name)}
    results[[name]] <- data.table(context=name,record=all)
    cat(name,length(all),"archived summary lines reproduced\n")
}
fwrite(rbindlist(results),file.path(evidence,"66_legacy_summaries.tsv"),sep="\t")
# These archived table snapshots are identical to the source tables
# already compared row-by-row in 66q3, 66r234 and 66s123.
for (test in c("66q3","66r234","66s123","66b1","66a1d","66f45")) {
    tab <- fread(file.path(evidence,paste0(test,".tsv")))
    stopifnot(nrow(tab)>0L,all(tab$failures==0L))
}
write_comparisons(tests,"66_legacy.tsv")
