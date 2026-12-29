# Numerical Hi-C responsibility in verification/report_tables.py::hic().
# Start from independently regenerated flags and model estimates. Use
# exact count and printed-label checks and the original 1e-8 absolute
# criterion on unrounded reported log odds and developmental ratios.
source("verification/contacts/compare.R")
d <- fread("31_panels/tables/adult_members.tsv.gz",na.strings=c("","NA"))
queries <- fread("31_panels/tables/adult_estimates.tsv")[,.(panel,query,target)]
stopifnot(nrow(queries)==110L,!anyDuplicated(queries))
cells <- lapply(seq_len(nrow(queries)),function(i) {
    row <- queries[i]
    feature <- sub("_[^_]+$","",row$query)
    direction <- sub(".*_","",row$query)
    selected <- d[assay==feature]
    group <- selected[[direction]]
    hit <- selected[[paste0("hit_",row$target)]]
    stopifnot(nrow(selected)>0L,!anyNA(group),!anyNA(hit))
    a <- sum(group & hit)
    n <- sum(group)
    b <- sum(!group & hit)
    m <- sum(!group)
    odds <- log2((a+.5)*(m-b+.5)/((b+.5)*(n-a+.5)))
    cbind(row,hits=a,n=n,other_hits=b,others=m,log2OR=odds)
})
cells <- rbindlist(cells)
z <- cells[query=="K119ub_up" & target=="A_cmpt"]
stopifnot(nrow(z)==1L,all(unlist(z[,.(hits,n,other_hits,others)])==c(12582,16415,20017,24233)),
          round(z$log2OR,3)==-.532)
tests <- list()
tests$overlap <- check_columns(cells,fread("../reviews/final/panel_recount.tsv"),"110 complete overlap tables",
                 c("panel","query","target"),exact=c("hits","n","other_hits","others"),tolerance=1e-8)
write_precise(cells,"verification/contacts/31_report_cells.tsv")
calls <- fread("30_loops/tables/calls.tsv")
rules <- c("historical","finest","cluster")
adult <- calls[age=="adult" & rule%in%rules,.(rule,n,n_hit=up+down)]
tests$calls <- check_columns(adult,data.table(rule=rules,n=c(38053,38066,38069),n_hit=c(8354,7055,8204)),
                          "three selection rules","rule")
target <- c("pc","u10_near","hmc","mc")
estimate <- fread("36_architecture/tables/development_ratios.tsv")[match=="mid" & assay%in%target]
reference <- fread("../investigations/architecture/results/development_ratios.tsv")[match=="mid" & assay%in%target]
estimate[, restored := age_m/age_c]
stopifnot(max(abs(estimate$restored-estimate$ratio))<1e-8)
tests$age <- check_columns(estimate,reference,"age ratios and intervals","assay",
                     fields=c("age_c","age_m","ratio","lib_lo","lib_hi"),tolerance=1e-8)
tests$labels <- check_columns(estimate[,.(assay,value=round(restored,3),lower=round(lib_lo,3),upper=round(lib_hi,3))],
               data.table(assay=target,value=c(1.069,.774,.715,.637),lower=c(.944,.619,.680,.578),
                          upper=c(1.199,.951,.753,.701)),"four rounded report rows","assay")
print(z)
print(adult)
print(estimate)
write_comparisons(tests,"31_report_tables.tsv")
