# Rscript verification/contacts/check_91i.R
source("verification/contacts/compare.R")
dir <- "91_alignment/tables/fits"
audit <- "../reviews/opus_audit/align_filters/results"
files <- list.files(dir,"[.]rds$",full.names=TRUE)
results <- lapply(files,readRDS)
actual <- rbindlist(lapply(results,"[[","summary"))
checks <- list()
# Archived summaries store only threshold counts and four-decimal factors.
# Gene effects and memberships are checked separately against real reports
# and the historical overlap counts.
for (v in unique(actual$version)) {
    b <- fread(file.path(audit,paste0(v,"_deseq_summary.tsv")))
    checks[[v]] <- check_columns(actual[version==v & setting!="Q15LAB_exact"],b,v,keys="setting")
}
a <- readRDS(file.path(dir,"mecp2s48lab_Q15LAB.rds"))$estimates
b <- readRDS(file.path(dir,"mecp2s48lab_Q15LAB_exact.rds"))$estimates
stopifnot(identical(a$site,b$site))
changes <- data.table(site=a$site,delta_log2FC=b$log2FC-a$log2FC,delta_q=b$padj-a$padj,
                      before=a$direction,after=b$direction)
write_precise(changes,"verification/contacts/91i_s48_fractional.tsv.gz")
print(changes[,.(changed=sum(before!=after),max_log2FC=max(abs(delta_log2FC),na.rm=TRUE),
                 max_q=max(abs(delta_q),na.rm=TRUE))])
stopifnot(nrow(actual)==42L)
write_comparisons(checks,"91i.tsv")
