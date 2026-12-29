# Rscript verification/contacts/check_66t4.R
# Require exact assignments, coordinate order, Wilcoxon scores and
# decisions. Allow 1e-11 absolute plus 1e-10 relative on tabulated values.
source("verification/contacts/compare.R")
out <- "66_noncg/tables/legacy86"
lab <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables"
read <- function(folder,filename) as.data.table(read.delim(file.path(folder,filename),check.names = FALSE))
x <- read(out,"gene_matrix.tsv.gz")
current <- read(lab,"59_quadrant_master.tsv")
old <- read(lab,"60_mecp2_down_gene_table.tsv")
status <- read(lab,"60_mecp2_status_stats.tsv")
full <- copy(x)
full[, `:=`(mecp2_nearest_fdr = selected_fdr,mecp2_n_peaks = fifelse(restricted,mecp2_n_peaks,NA_integer_))]
loss <- full[simple_status == "MeCP2 Down"]
loss[, mecp2_mean_fold := simple]
profiles <- read(out,"profiles.tsv")
tests <- c("n","wilcox_V","mw_updown_W","mw_downns_W","mw_upns_W")
reported <- profiles[version == "simple"]
reconstructed <- merge(status,reported,by = c("group","mark"))
stopifnot(all((reconstructed$wilcox_q.x < .05) == (reconstructed$wilcox_q.y < .05)))
write_comparisons(list(
    check_columns(full,current,"59 weighted","gene",tolerance = 1e-11,relative = 1e-10,exact = c("start","end","mecp2_n_peaks")),
    check_columns(loss,old,"60 original loss genes","gene",fields = setdiff(names(old),"is_key_gene"),tolerance = 1e-11,relative = 1e-10),
    check_columns(reported,status,"60 group tests",c("group","mark"),tolerance = 1e-11,relative = 1e-10,exact = tests)
),"66t4.tsv")
