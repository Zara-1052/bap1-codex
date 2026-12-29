# Rscript verification/contacts/check_66k4a.R
# Exact source coordinates, multiplicity and original row order.
source("verification/contacts/compare.R")
source("shared/formats.R")
path <- "/data2/codex/work/retained/noncg/matched_dna"
checks <- list()
for (ch in paste0("chr",1:19)) {
    x <- readRDS(file.path("66_noncg/motifs",paste0(ch,"_masks.rds")))
    y <- read_npz(file.path(path,paste0(ch,"_masks.npz")))
    stopifnot(setequal(names(x),names(y)))
    for (key in names(x)) {
        z <- as.data.table(y[[key]])
        setnames(z,c("start","end"))
        checks[[paste(ch,key)]] <- check_columns(x[[key]],z,paste(ch,key))
    }
}
write_comparisons(checks,"66k4a.tsv")
