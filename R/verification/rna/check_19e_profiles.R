# From research/R in mariner_env run   Rscript verification/rna/check_19e_profiles.R
source("19_long_genes/matching.R")
ref <- "verification/rna/reference_19e"
out <- "19_long_genes/tables"
records <- list()
for (tag in c("lab100","lab25")) {
  arrays <- read_npz(file.path(ref,paste0(tag,".npz")))
  data <- readRDS(file.path(out,paste0(tag,"_genes_unrounded.rds")))
  assays <- readRDS(file.path(out,paste0(tag,"_profiles.rds")))
  stopifnot(identical(data$gid,readLines(file.path(ref,paste0(tag,"_ids.txt")))))
  record <- function(key,field,x,y,exact = FALSE) {
    a <- as.numeric(x)
    b <- as.numeric(y)
    stopifnot(identical(dim(x),dim(y)),length(a) == length(b))
    missing <- sum(xor(is.na(a),is.na(b)))
    delta <- abs(a-b)
    ok <- if (exact) delta == 0 else delta <= 1e-12+1e-12*abs(b)
    data.frame(tag,key,field,n = length(a),missing,different_bits = sum(a != b,na.rm = TRUE),
       max_abs = max(delta,na.rm = TRUE),outside = sum(!ok,na.rm = TRUE))
  }
  columns <- c(external_terms,state_terms)
  for (i in seq_along(columns)) {
    records[[length(records)+1L]] <- record("gene",columns[i],data[[columns[i]]],arrays$genes[,i])
  }
  for (key in names(assays)) for (field in c("design","matrix","beta","base","change","mean","valid")) {
    observed <- assays[[key]][[if (field == "matrix") "x" else field]]
    expected <- arrays[[paste0(key,"__",field)]]
    records[[length(records)+1L]] <- record(key,field,observed,expected,field %in% c("design","valid"))
  }
}
checks <- do.call(rbind,records)
write.table(checks,"verification/rna/19e_profiles.tsv",sep = "\t",row.names = FALSE,quote = FALSE)
print(subset(checks,missing > 0 | outside > 0))
stopifnot(!any(checks$missing != 0),all(checks$outside == 0))
cat(nrow(checks),"joint covariate and assay fields,",sum(checks$n),"values\n")
