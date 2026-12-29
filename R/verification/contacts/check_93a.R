# Rscript verification/contacts/check_93a.R
source("verification/contacts/compare.R")
v <- "../reviews/opus_audit/astra_unreviewed/results"
out <- "93_rechecks/tables"
read <- function(f) fread(file.path(out,f))
checks <- list()
cutoffs <- read("lineage_cutoffs.tsv")
stopifnot(all(cutoffs$at_threshold==cutoffs$selected_at_threshold))
# Four fixed decimal places in the audit output. Test the rendered
# precision exactly. Independently check every eligible ID from 21b.
for (id in c("lineage_agreement","oriented_estimates")) {
    x <- read(paste0(id,".tsv"))
    for (field in setdiff(names(x),c("band","batch","eligible","selected")))
        set(x,j=field,value=round(x[[field]],4))
    contrast <- id=="oriented_estimates"
    prior <- if (contrast) "asymmetry_oriented_unbalanced.tsv" else "asymmetry_split_r.tsv"
    checks[[id]] <- check_columns(x,fread(file.path(v,prior)),id,keys=if (contrast) c("band","batch") else "band")
}
fresh <- read("lineage_membership.tsv.gz")
skipped <- read("lineage_omissions.tsv.gz")
control <- rbindlist(lapply(paste0("chr",1:19),function(chr)
    fread(file.path("21_variant/tables/arms",paste0(chr,"_support.tsv.gz")))[reference=="lineage"]))
checks$eligible <- check_columns(rbind(fresh,skipped,fill=TRUE),control,"all center exclusions",
           keys=c("chrom","id","band"),fields="eligible")
recomputed <- fread("21_variant/tables/ub_2_to_5_kb_orientation.tsv.gz")
d <- merge(fresh[band==3],recomputed[,.(chrom,id,band,center,study=selected,ub_A,ub_B)],
          by=c("chrom","id","band","center"),all=TRUE)
stopifnot(!anyNA(d))
write_precise(d[study!=selected],"verification/contacts/93a_selection_difference.tsv")
print(d[,.(members=.N,max_change=max(abs(A-ub_A)),direction_changes=sum(sign(A)!=sign(ub_A))),
        by=.(selected,study)])
write_comparisons(checks,"93a.tsv")
