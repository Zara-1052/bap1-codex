# From research/R run   Rscript verification/rna/check_18rs.R
source("verification/rna/local_checks.R")
source("shared/measurements.R")
checks <- rbind(local_sheet("summit_cases.tsv","site_id"),
                local_sheet("summit_case_libraries.tsv",c("site_id","sample")),
                local_sheet("tile_case_libraries.tsv",c("site_id","sample","strand")),
                local_sheet("tile_case_annotation_M25.tsv.gz"),local_sheet("tile_case_annotation_M10.tsv.gz"))
# The original Parquet chromatin values are binary32. Pandas wrote their
# shortest round-trip decimal; R writes all double digits. Decode the
# archived text back to binary32 and require the original value exactly.
file <- "tile_cases.tsv.gz"
a <- read_check(file.path(out,file))
b <- read_check(file.path(ref,file))
single <- unlist(lapply(c("k4","ring","ring_extra","atac","ac","ac12","k27","k27_12"),function(mark) {
  paste0(mark,c("_c","_d","_df"))
}))
for (field in single) {
  b[[field]] <- float32(as.numeric(b[[field]]))
  a[[field]] <- as.numeric(a[[field]])
}
checks <- rbind(checks,compare_sheet(a,b,file,"site_id",exact = single,hits = "hostmodel_padj",
                                    signed = c("hostmodel_log2FoldChange","effect_frag","effect_focal","effect_outward")))
write_checks(checks,file.path(v,"18rs.tsv"))
