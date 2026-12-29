# Rscript verification/contacts/check_91e.R
source("verification/contacts/compare.R")
audit <- "../reviews/opus_audit/align_filters"
out <- "91_alignment/tables"
read <- function(path) fread(path,colClasses=list(character=intersect(c("date","pair"),names(fread(path,nrows=0)))))
checks <- list()
outputs <- list(megabase_ub_maps=c("chrom","mb"),megabase_ub_filters=c("mark","setting"),
   megabase_all_marks_filters=c("mark","setting"),megabase_chr8_block="setting",
   chr8_block_per_library="lib",chr8_block_by_date="date")
# The maps are rounded to four decimals. The independent chr8 check
# retains doubles. Allow 1e-13 for sums and log2.
for (tag in names(outputs)) {
    verifier <- startsWith(tag,"chr8")
    file <- paste0(tag,if (tag=="megabase_ub_maps") ".tsv.gz" else ".tsv")
    a <- read(file.path(out,file))
    b <- read(file.path(audit,if (verifier) "verify/results" else "results",file))
    if (!verifier) for (v in names(b)[vapply(b,is.numeric,TRUE)]) set(a,j=v,value=round(a[[v]]*1e4)/1e4)
    checks[[tag]] <- check_columns(a,b,tag,keys=outputs[[tag]],tolerance=if (verifier) 1e-13 else 0,
                  exact=c("total","total_low","block_all","block_low","block_high","mut_block_low","ctrl_block_low"))
}
reg <- "../investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz"
orig <- read(reg)[mark=="H2AK119ubLate"]
a <- read(file.path(out,"megabase_by_pair.tsv.gz"))[mark=="H2AK119ubLate" & setting=="Q30D"]
a[,`:=`(m=q_mut,c=q_ctrl,date=pair)]
checks$original <- check_columns(a,orig,"all original 1 Mb cells",keys=c("chrom","mb","date"),
                 fields=c("m","c","quiet_bp","lr"),tolerance=1e-13,exact=c("m","c","quiet_bp"))
low <- read(file.path(out,"low_fraction_summary.tsv"))
checks$low <- check_columns(as.data.table(round(as.matrix(low),3)),
        data.table(all=.027,loss20=.057,loss100=.097,gain20=-.173,spearman=-.227),
        "low-fraction log")
write_comparisons(checks,"91e.tsv")
