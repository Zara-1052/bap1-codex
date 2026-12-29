# Rscript verification/contacts/check_66h1.R
# Require exact matching of integer counts and every directly constructed
# position difference after matching the order of the double accumulation.
source("verification/contacts/compare.R")
source("66_noncg/shared_non_cg.R")
old <- "/data2/codex/work/retained/noncg/matched"
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste0("chr",1:19,collapse = ",")), ",", fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX", "")
h5 <- reticulate::import("h5py", convert = FALSE)
checks <- list()
for (ch in targets) {
    a <- h5$File(paired_path(ch), "r")
    b <- h5$File(file.path(old, paste0(ch,".h5")), "r")
    stopifnot(all(read_region_matrix(a,"row") == read_region_matrix(b,"row")))
    for (label in c("contexts","comparisons")) {
        stopifnot(identical(as.character(unlist(reticulate::py_to_r(a$attrs[[label]]))),
                            as.character(unlist(reticulate::py_to_r(b$attrs[[label]])))))
    }
    p <- fread(file.path("66_noncg/paired",paste0(ch,"_probes.tsv")))
    stopifnot(nrow(p) == 144L, max(p$max_error) <= 1e-7)
    for (key in c("emseq/n","emseq/d","wgbs/n","wgbs/d")) {
        x <- read_region_matrix(a,key)
        y <- read_region_matrix(b,key)
        stopifnot(identical(dim(x),dim(y)))
        for (i in 1:7) {
            g <- as.data.table(x[,i,])
            h <- as.data.table(y[,i,])
            setnames(g,pair_contexts)
            setnames(h,pair_contexts)
            label <- paste(ch, key, pair_names[i])
            checks[[label]] <- check_columns(g,h,label)
        }
    }
    a$close()
    b$close()
}
write_comparisons(checks, paste0("66h1",tag,".tsv"))
