# Rscript verification/contacts/check_91f.R
source("verification/contacts/compare.R")
out <- "91_alignment/tables"
audit <- "../reviews/opus_audit/align_filters"
ref <- function(name) fread(file.path(audit,"results",name),na.strings=c("","NA"))
read <- function(name) fread(file.path(out,name))
checks <- list()
at_digits <- function(x,n) {
    for (v in names(x)[vapply(x,is.numeric,TRUE)]) set(x,j=v,value=round(x[[v]]*10^n)/10^n)
    x
}
# Site counts, assignment and calls are exact. The archived unrounded
# fractions allow 1e-15 for a single division and subtraction.
for (id in c("mecp2_adult","ring1b_3rep","p12ub_250823","adultub_fullpeak")) {
    prior <- if (id=="adultub_fullpeak") "adultub" else id
    a <- read(paste0("site_fractions_",id,".tsv.gz"))
    b <- ref(paste0("site_fractions_",prior,".tsv.gz"))
    checks[[id]] <- check_columns(a,b,paste(id,"site assignments"),keys=c("site","genotype"),
                 tolerance=1e-15,exact=c("n_Q0","chrom","start","end","call"))
    if (id=="adultub_fullpeak") next
    checks[[paste0(id,"_match")]] <- check_columns(at_digits(read(paste0("count_match_",id,".tsv")),4),
            ref(paste0(id,"_count_match_by_setting.tsv")),paste(id,"normalized matches"),keys=c("column","setting"))
    for (version in if (id=="mecp2_adult") id else c(id,paste0(id,"_x2"))) {
        checks[[paste0(version,"_validation")]] <- check_columns(at_digits(read(paste0("count_validation_",version,".tsv")),5),
             ref(paste0(version,"_count_validation.tsv")),paste(version,"Q15 counts"),keys="column")
    }
}
checks$sizes <- check_columns(at_digits(read("libsize_genotype_shift.tsv"),4),ref("libsize_genotype_shift.tsv"),
               "size effects",keys=c("run","setting"))
# Verify the independently re-extracted read-level denominators at Q0
# and Q15 against the real P12 DiffBind harness, including the unplaced.
d <- read("depth_inputs.tsv")[run=="p12ub_250823" & setting %in% c("Q0","Q15")]
p <- dcast(d,column~setting,value.var="libsize_reads_div2")
q <- fread(file.path(audit,"verify/logs/libsize_from_harness.log"),nrows=8,sep="\t",header=FALSE)
ref_q <- q[,.(column=V1,Q0=as.numeric(sub(".*=","",V2)),Q15=as.numeric(sub(".*=","",V3)))]
checks$denominator <- check_columns(p[,.(column,Q0=2*Q0,Q15=2*Q15)],ref_q,"real read library sizes",keys="column")
write_comparisons(checks,"91f.tsv")
