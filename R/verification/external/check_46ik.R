# Rscript verification/external/check_46ik.R
# Current release decimal parsing residuals and double-precision log
# differences are evaluated separately from exact decisions. Averages of
# <=14 library logs allow 1e-13 absolute. Site release has 9 digits.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "46_ring_dna/tables"
ref <- "../investigations/ring_dna/results"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna")
data.table::setDTthreads(1L)
x <- readRDS(file.path(tables,"properties.rds"))
old <- read_parquet(file.path(work,"properties.parquet"))
fields <- names(x)[vapply(x,is.double,TRUE)]
fields <- setdiff(fields,grep("(_row|_width|_center|^N_|^gu_N_|distance|^tss_|^n_|^gains_|_nref|^cpg|^island_edge|strict)$",
                             fields,value=TRUE))
fields <- fields[!grepl("(^N_|^gu_N_|^n_|^gains_|^tss_|^visible_|^distance_|nearest_tss)",fields)]
ev <- list(compare_tables(x,old,"properties",numeric_fields=fields,atol=1e-13,rtol=1e-14))
p <- read_tsv(file.path(tables,"peak_estimates.tsv.gz"))
ev$details <- compare_tables(p,file.path(ref,"peak_estimates.tsv.gz"),"core_details",
                             numeric_fields=names(p)[15:ncol(p)],rtol=5.01e-9,atol=1e-14)
ev$ring <- compare_tables(file.path(tables,"ring_raw_directions.tsv"),file.path(ref,"ring_raw_directions.tsv"),
    "raw_counts",c("method","role","window","panel","direction"),c("m","c","mean"),atol=1e-13,rtol=1e-14)
ev$subjects <- compare_tables(file.path(tables,"peak_sources.tsv"),file.path(ref,"peak_sources.tsv"),"peaks")
save_comparison(do.call(rbind,ev),"verification/external/46ik.tsv")
