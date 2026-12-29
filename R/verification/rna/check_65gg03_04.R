# Rscript verification/rna/check_65gg03_04.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
d <- query_genes("GST_gene_classes.tsv.gz")
checks <- list()
for (f in c("assigned_genes.tsv.gz","assigned_peaks.tsv.gz")) {
  file <- if (grepl("genes",f)) "all_genes.tsv.gz" else "assignments.tsv.gz"
  by <- if (grepl("genes",f)) "SYMBOL" else "input_row"
  checks[[f]] <- compare_audit(f,by=by,reference=refit_data(file))
}
checks$master <- compare_audit("59_quadrant_master.tsv",d,by="gene",
              reference=read_lab("59_quadrant_master.tsv"))
checks$groups <- compare_audit("GST_gene_classes.tsv.gz",d,by="gene")
checks$sign <- compare_audit("GST_sign_mismatches.tsv",by="gene")
checks$weights <- compare_audit("GST_weighting_sensitivity.tsv",by="comparison",tol=1e-10)
checks$profiles <- compare_audit("GST_profile_revisions.tsv",by=c("definition","GST_class","mark"))
lines <- readLines(file.path(old_audit,"GST_class_crosswalk.tsv"))
cells <- strsplit(lines,"\t",fixed=TRUE)
rows <- vector("list",length(cells)-3L)
for (i in 4:length(cells)) {
  rows[[i-3L]] <- data.frame(legacy_classes=cells[[i]][1],cached=as.logical(cells[[i]][2]),
                       classes_any=cells[[1]][-(1:2)],classes_nearest=cells[[2]][-(1:2)],
                       n=as.integer(cells[[i]][-(1:2)]))
}
source <- do.call(rbind,rows)
x <- query_genes("GST_class_crosswalk.tsv")
all <- merge(source[1:4],x,by=names(source)[1:4],all=TRUE)
all$n[is.na(all$n)] <- 0L
checks$classes <- compare_audit("GST_class_crosswalk.tsv",all,by=names(source)[1:4],reference=source)
finish_gst(checks,"g03_04")
