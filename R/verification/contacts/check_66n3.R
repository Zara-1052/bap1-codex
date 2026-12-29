# Rscript verification/contacts/check_66n3.R
# Require every fragment count, length band, condition and denominator
# to agree exactly. Check the signs subsets against all direct probes.
source("verification/contacts/compare.R")
source("66_noncg/GST_fragments.R")
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
prior <- "/data2/codex/work/retained/noncg/frag_counts"
checks <- list()
for (id in gst_files(gst_catalog())$track) {
    x <- readRDS(file.path(gst_fragment_dir,paste0(id,"_counts.rds")))
    y <- fread(file.path(prior,paste0(id,".tsv")))
    stopifnot(nrow(x$probes) == 304L,all(x$probes$direct == x$probes$measured))
    checks[[id]] <- check_columns(x$counts[version == "historical"],y,id,c("label","span","counting"))
    contrast <- x$counts[!(assay == "ATAC" & subset == "bothup"),uniqueN(n_frags),by = .(label,span,counting)]
    stopifnot(all(contrast$V1 == 1L))
}
write_comparisons(checks,paste0("66n3",tag,".tsv"))
