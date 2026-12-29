# From research/R run   Rscript verification/rna/check_requantified_age.R
# Only random Salmon re-estimation has changed. The two workbook data
# sources, biological strata and release-based input labels are fixed.
suppressPackageStartupMessages(library(dplyr))
old <- "11_workbooks/tables"
new <- "10_rna/requantified/age"
out <- "verification/rna/requantified"
records <- list()
for (name in c("cross_products","cross_strata","stratum_influence","call_summary","interactions",
               "age_figure_counts","age_figure_labels","age_figure_group_pairs","age_figure_intervals",
               "influence","influence_by_sample")) {
  file <- paste0(name,".tsv")
  sample <- startsWith(name,"influence")
  x <- read.delim(file.path(if (sample) "10_rna/tables" else old,file))
  y <- read.delim(file.path(if (sample) "10_rna/requantified/models" else new,file))
  static <- intersect(c("gene","panel","scale","scope","metric","stage","source","id","omitted","model",
                        "left","right","cohort","age","same_stage","criterion","family","cut"),names(x))
  stopifnot(identical(x[static],y[static]),identical(names(x),names(y)),nrow(x) == nrow(y))
  for (key in names(x)[vapply(x,is.numeric,logical(1))]) {
    a <- x[[key]]
    b <- y[[key]]
    delta <- abs(b-a)
    i <- which.max(delta)
    records[[length(records)+1L]] <- data.frame(file,field = key,n = nrow(x),missing = sum(xor(is.na(a),is.na(b))),
            changed = sum(a != b,na.rm = TRUE),sign_changed = sum(sign(a) != sign(b),na.rm = TRUE),
            max_abs = delta[i],record = i,retained = a[i],fresh = b[i])
  }
  prefix <- setdiff(names(x),static)
  names(x)[match(prefix,names(x))] <- paste0("retained_",prefix)
  names(y)[match(prefix,names(y))] <- paste0("fresh_",prefix)
  joined <- bind_cols(x,y[setdiff(names(y),static)])
  readr::write_tsv(joined,file.path(out,paste0("paired_",file)))
}
summary <- bind_rows(records)
readr::write_tsv(summary,file.path(out,"age_and_influence.tsv"))
print(filter(summary,field %in% c("mean","median","coefficient","called","adult_bigger")))
