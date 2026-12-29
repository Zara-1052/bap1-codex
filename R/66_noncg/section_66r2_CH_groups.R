# 66_noncg/section_66r2_CH_groups.R
# How does reference CH differ across local 5mCG and GST classes?
# Unit  one GST interval with an integrated whole-cerebellum reference signal
# Inputs  66r1 signal matrix and the peak group labels inherited from 66q3
# Outputs  66_noncg/tables/legacy58/{comparison,peak_groups,detection,
#          rank_tests,pooled,three_groups}.tsv or .tsv.gz
# Working directory  research/R. Rscript 66_noncg/section_66r2_CH_groups.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy58"
peaks <- readRDS(file.path(out,"peak_signal.rds"))
reference <- "CG-Concordant"
candidate <- "Non-CG Candidate"
loss <- "MeCP2 Down"

# 66r2.1  Compare the two sets defined among GST gains, with losses as
# a separate group. The summary percentages count unmeasured peaks in
# the denominator. The detection test below requires measured signal.
concordant <- peaks[peak_group == reference]
summary <- peaks[,.(n = .N,
    median_ch = median(ecker_ch,na.rm = TRUE),mean_ch = mean(ecker_ch,na.rm = TRUE),
    pct_ch_detected = 100 * sum(ecker_ch > 0,na.rm = TRUE) / .N,
    median_cg = median(ecker_cg,na.rm = TRUE),mean_cg = mean(ecker_cg,na.rm = TRUE),
    median_evoc_chg = median(evoc_chg_mean,na.rm = TRUE),median_evoc_chh = median(evoc_chh_mean,na.rm = TRUE),
    pct_evoc_chg_detected = 100 * sum(evoc_chg_mean > 0,na.rm = TRUE) / .N,
    pct_evoc_chh_detected = 100 * sum(evoc_chh_mean > 0,na.rm = TRUE) / .N),by = .(group = peak_group)]
compare_group <- function(a,b,field,left,right) {
    x <- a[[field]]
    y <- b[[field]]
    test <- wilcox.test(x,y)
    data.table(left,right,field,first = sum(is.finite(x)),second = sum(is.finite(y)),
        pos_first = sum(x > 0,na.rm = TRUE),pos_second = sum(y > 0,na.rm = TRUE),
        median_first = median(x,na.rm = TRUE),median_second = median(y,na.rm = TRUE),
        W = unname(test$statistic),p = test$p.value)
}
sets <- list()
for (label in c(candidate,loss)) {
    rows <- peaks[peak_group == label]
    for (field in c("ecker_ch","ecker_cg","evoc_chg_mean","evoc_chh_mean")) {
        key <- paste(label,field)
        sets[[key]] <- compare_group(rows,concordant,field,label,reference)
        if (startsWith(field,"ecker_")) {
            name <- paste0("wilcox_",sub("ecker_","",field),"_vs_concordant_p")
            summary[group == label,(name) := sets[[key]]$p]
        }
    }
}
sets$direction <- compare_group(peaks[mecp2_class == "MeCP2 Up"],peaks[mecp2_class == loss],
                                "ecker_ch","MeCP2 Up",loss)
tests <- rbindlist(sets)
print(summary)
print(tests)
write_precise(summary,file.path(out,"peak_groups.tsv"))
write_precise(tests,file.path(out,"rank_tests.tsv"))

# 66r2.2  A nonzero amount and detection are distinct questions ---------
# Every measured member of both gain groups can be positive, in which
# case the detection table has an empty row and no identifiable odds ratio.
counts <- peaks[peak_group %in% c(candidate,reference,loss) & is.finite(ecker_ch),
         .(detected = sum(ecker_ch > 0),total = .N,pct = 100 * sum(ecker_ch > 0)/.N),by = .(group = peak_group)]
compare <- counts[match(c(candidate,reference),group)]
tab <- rbind(detected = compare$detected, absent = compare$total - compare$detected)
test <- fisher.test(tab)
detection <- data.table(estimated = unname(test$estimate),p = test$p.value,
         point_identifiable = all(rowSums(tab) > 0 & colSums(tab) > 0))
print(tab)
print(detection)
write_precise(counts,file.path(out,"detection.tsv"))
write_precise(detection,file.path(out,"comparison.tsv"))

# 66r2.3  Preserve the pooled association before separating directions
# Gain and loss were chosen on the response. Comparing the pooled rank
# association with the association among gains addresses different questions.
selected <- peaks[mecp2_class != "Not Significant" & is.finite(ecker_ch) & is.finite(residual)]
rho <- cor.test(selected$residual,selected$ecker_ch,method = "spearman",exact = FALSE)
correlation <- data.table(metric = "residual_vs_ecker_ch",rho = unname(rho$estimate),p_value = rho$p.value,n = nrow(selected))
print(correlation)
write_precise(correlation,file.path(out,"pooled.tsv"))
display <- peaks[is.finite(ecker_ch)]
set.seed(42L)
others <- which(display$mecp2_class == "Not Significant")
if (length(others) > 10000L) others <- sample(others,10000L)
display <- display[c(which(display$mecp2_class != "Not Significant"),others)]
write_precise(display[,.(chr,start,end,mecp2_class,ecker_ch)],file.path(out,"three_groups.tsv.gz"))
cat("Saved group measurements, nominal tests and the historical direction sample in",out,"\n")
