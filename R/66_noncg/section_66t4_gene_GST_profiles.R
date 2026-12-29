# 66_noncg/section_66t4_gene_GST_profiles.R
# Did the earlier gene violin and mean-change plot use the same GST groups?
# Unit  one gene in each measurement-specific sample
# Inputs  66t2 nearest GST tests and 66t3 DNA, chromatin and accessibility
# Outputs  66_noncg/tables/legacy86/{gene_matrix.tsv.gz,version_changes.tsv,
#          profiles.tsv,profile_differences.tsv,violin.tsv,cohort_overlap.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66t4_gene_GST_profiles.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
assignment <- readRDS(file.path(out,"gst_assignment.rds"))
annotation <- readRDS(file.path(out,"gene_marks.rds"))$genes
types <- c("MeCP2 Up","MeCP2 Down","Not Significant")
marks <- c(k119ub_bw = "gb_log2fc",k119ub_db = "k119ub_fold",mc = "mc_diff",hmc = "hmc_diff",
           k27ac = "k27ac_fold",k27me3 = "k27me3_fold")

# 66t4.1  Join on the symbol and use knownGene boundaries in the export
# All four mark measurements can be absent. A lack of an exported GST
# test must not be confused with an observed nonsignificant test.
fields <- c("gene","mc_ctrl","mc_mut","mc_diff","mc_q","mc_sig","hmc_ctrl","hmc_mut","hmc_diff","hmc_q","hmc_sig",
            "chromatin_state","k27ac_fold","k27ac_fdr","k27me3_fold","k27me3_fdr","k119ub_fold","k119ub_fdr")
genes <- annotation[,..fields][assignment$matrix,on = "gene"]
stopifnot(!anyDuplicated(genes$gene),nrow(genes) == nrow(assignment$matrix))
# The June 59 export used Other for this class, before its relabeling.
genes[chromatin_state == "Unmarked",chromatin_state := "Other"]
genes[, full_measured := fifelse(available,full_status,NA_character_)]
changes <- genes[simple_status != weighted_status,
    .(gene,nearest,mecp2_n_peaks,selected_fdr,simple,weighted,simple_status,weighted_status,gb_log2fc)]
print(changes)
write_precise(changes,file.path(out,"version_changes.tsv"))
write_precise(genes,file.path(out,"gene_matrix.tsv.gz"))

# 66t4.2  Rebuild the violin on finite gene-body signal, including
# measurements above the threshold in just one genotype. Compare the
# unweighted and weighted assignments. The third branch keeps every
# nearest GST call, regardless of whether its 5mCG DMR is significant.
versions <- c(simple = "simple_status", weighted = "weighted_status", all_GST = "full_measured")
summary <- overlap <- list()
for (name in names(versions)) {
    column <- versions[[name]]
    x <- genes[is.finite(gb_log2fc) & !is.na(get(column))]
    x[, group := get(column)]
    bounds <- quantile(x$gb_log2fc,c(.005,.995))
    summary[[name]] <- x[,.(n = .N,mean = mean(gb_log2fc),median = median(gb_log2fc),q1 = quantile(gb_log2fc,.25),
        q3 = quantile(gb_log2fc,.75),low = bounds[1],high = 1.3*bounds[2]),by = group]
    overlap[[name]] <- x[,.(n = .N,gain_without_significant_mc = sum(any_gain_without_mc),
                missing_GST = sum(!available),outside_11_table = sum(!restricted),
                one_condition = sum(gb_signal_class == "one_condition")),by = group]
}
violin <- rbindlist(summary,idcol = "version")
overlap <- rbindlist(overlap,idcol = "version")
print(violin)
print(overlap)
write_precise(violin,file.path(out,"violin.tsv"))
write_precise(overlap,file.path(out,"cohort_overlap.tsv"))

# 66t4.3  Recompute the plotted means and nominal interval with each rule
# For the original mean plot the H2AK119ub BigWig requires both conditions
# above threshold. The other assays use any measured change.
mark_profiles <- function(d,field) {
    results <- list()
    for (label in names(marks)) {
        source <- marks[[label]]
        keep <- is.finite(d[[source]]) & !is.na(d[[field]])
        if (label == "k119ub_bw") keep <- keep & d$gb_signal_class == "quantifiable"
        x <- d[keep,.(group = get(field),value = get(source))]
        by_status <- lapply(types,function(status) {
            value <- x[group == status,value]
            tt <- t.test(value,mu = 0)
            wt <- wilcox.test(value,mu = 0,exact = FALSE)
            data.table(group = status,mark = label,n = length(value),mean = mean(value),median = median(value),
                 ttest_t = unname(tt$statistic),ttest_p = tt$p.value,wilcox_V = unname(wt$statistic),
                 wilcox_p = wt$p.value,sd = sd(value))
        })
        summary <- rbindlist(by_status)
        summary[, `:=`(ttest_q = p.adjust(ttest_p,"BH"),wilcox_q = p.adjust(wilcox_p,"BH"))]
        # Adjust the three between-group tests separately within each mark.
        contrasts <- list(updown = c(1,2),downns = c(2,3),upns = c(1,3))
        pairs <- lapply(contrasts,function(j) {
            w <- wilcox.test(x[group == types[j[1]],value],x[group == types[j[2]],value],exact = FALSE)
            c(W = unname(w$statistic),p = w$p.value)
        })
        raw <- vapply(pairs,function(z) z["p"],0)
        corrected <- p.adjust(raw,"BH")
        for (tag in names(pairs)) {
            values <- c(pairs[[tag]],q = unname(corrected[tag]))
            summary[, (paste("mw",tag,names(values),sep = "_")) := as.list(values)]
        }
        results[[label]] <- summary
    }
    table <- rbindlist(results)
    # 86D backed out a standard error from the signed one-sample t.
    table[, se := fifelse(ttest_t == 0,NA_real_,abs(mean / ttest_t))]
    table[, `:=`(ci_lo = mean - 1.96 * se,ci_hi = mean + 1.96 * se,sig = fifelse(wilcox_q < .05,"*","ns"))]
    stopifnot(max(abs(table$se - table$sd / sqrt(table$n)),na.rm = TRUE) < 1e-12)
    table
}
summaries <- lapply(versions,function(field) mark_profiles(genes,field))
profiles <- rbindlist(summaries,idcol = "version")
print(profiles[mark == "k119ub_bw",.(version,group,n,mean,ci_lo,ci_hi,wilcox_q)])
write_precise(profiles,file.path(out,"profiles.tsv"))
changes <- merge(summaries$simple,summaries$weighted,by = c("mark","group"),suffixes = c("_simple","_weighted"))
changes[, `:=`(delta_n = n_weighted - n_simple,delta_mean = mean_weighted - mean_simple,
         significance_switch = sig_simple != sig_weighted)]
write_precise(changes,file.path(out,"profile_differences.tsv"))
cat("Saved profiles and classification sensitivities in",out,"\n")
