# Recheck site-wide measurements and every stored sub-bin membership
# against the original arrays. Low-coverage rows retain their individual
# library counts. No measurements may appear in the empty window.
source("verification/contacts/architecture.R")
source("shared/formats.R")
d <- readRDS(file.path(tables36, "dna_histones.rds"))
sites <- readRDS(file.path(tables36, "regional_sites.rds"))
checks <- list()
for (file in c("low_coverage.tsv","dyad_checks.tsv","site_counts.tsv")) {
    checks[[file]] <- verify_architecture(file, absolute = 1e-12)
}
old <- fread(file.path(original36, "omics_values.tsv.gz"), select = names(d$values))
checks$measurements <- check_columns(d$values, old, "individual DNA and signal",
                                    tolerance = 1e-12, relative = 5.1e-11, exact = "idx")
old25 <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/multi25.parquet",
                                   c("chrom","start","end","clean","ncg")))
ref <- fread(file.path(original36, "reference.tsv.gz"), select = c("idx","chrom","center","valid"))
old25[, center := (start + 500000L) %/% 1000000L * 1000000L]
selected <- ref[valid == TRUE][old25[clean == TRUE], on = .(chrom,center), nomatch = NULL]
checks$bins <- check_columns(d$bins, selected[, .(chrom,start,end,idx,ncg)],
                            "25 kb selection", keys = c("chrom","start"))
for (ch in names(sites)) {
    original <- read_npz(file.path("/data2/codex/work/retained/cg", paste0(ch, ".npz")), c("pos","rates"))
    common <- rowSums(matrix(original$rates >= 0, nrow = length(original$pos))) == 32L
    panel <- selected[chrom == ch]
    parent <- match(original$pos %/% 25000L, panel$start %/% 25000L)
    i <- which(common & !is.na(parent))
    checks[[ch]] <- check_columns(sites[[ch]], list(site_row = i, idx = panel$idx[parent[i]]), ch)
}
stopifnot(identical(d$coordinates$idx[d$n_common == 0L], 830L))
write_comparisons(checks, "36e1.tsv")
