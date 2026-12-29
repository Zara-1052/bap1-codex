# Rscript verification/external/check_46h.R
# Exact grid, order, counts, support and all float32 estimates.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "46_ring_dna/tables"
ref <- "../investigations/ring_dna/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna")
x <- readRDS(file.path(tables,"joint.rds"))
old <- read_npz(file.path(retained,"joint.npz"))
ev <- list(support=compare_tables(file.path(tables,"joint_support.tsv"),
                     file.path(ref,"joint_support.tsv"),"support"))
anchors <- readRDS(file.path(tables,"anchors.rds"))
fields <- c("panel","row","center",grep("^(gu_)?N_",names(anchors),value=TRUE))
ev$sites <- compare_tables(anchors[fields],read_tsv(file.path(ref,"anchors.tsv.gz"))[fields],"summits")
stopifnot(all(old$center==x$center),all(old$ref==x$row),all(dimnames(x$joint)[[3]]==old$samples))
for (name in c("lab","joint","n")) {
  key <- name
  stopifnot(all(dim(x[[name]])==dim(old[[key]])))
  for (k in 1:4) {
    label <- paste(name,k,sep="_")
    v <- old[[key]][,k, ]
    actual <- x[[name]][,k, ]
    colnames(v) <- colnames(actual)
    ev[[label]] <- compare_tables(as.data.frame(actual),as.data.frame(v),label)
  }
}
save_comparison(do.call(rbind,ev),"verification/external/46h.tsv")
