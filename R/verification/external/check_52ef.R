# Rscript verification/external/check_52ef.R
# Check the 15-digit chromosome exchanges before aggregation, allowing
# 1e-9 absolute near zero and 1e-12 relative for addition and subtraction
# after long binary64 prefix sums. Ten-digit summary tables get one
# displayed step. Eligibility, omissions across zero and counts are exact.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
ref <- "../investigations/counts"
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/quant/check_sites")
tables <- "52_neighbors/tables"
a <- read_tsv(file.path(tables,"site_inputs.tsv"))
b <- read_tsv(file.path(ref,"results/site_inputs.tsv"))
sha <- function(file) digest::digest(file=file,algo="sha256")
stopifnot(identical(a$chrom,b$chrom),all(a$code==sha("52_neighbors/section_52e_exact_products.R")),
          all(b$code==sha(file.path(ref,"exact_sites.py"))))
checks <- list()
fields <- c("chrom","panel","window","support","n","sites","any_low","any_old_missing")
for (i in seq_len(nrow(a))) {
  chr <- a$chrom[i]
  old <- file.path(packed,paste0(chr,".tsv"))
  fresh <- file.path("52_neighbors/exact",paste0(chr,".tsv"))
  stopifnot(a$sha[i]==sha(fresh),b$sha[i]==sha(old))
  y <- read_tsv(old)
  checks[[chr]] <- compare_tables(fresh,y,chr,numeric_fields=setdiff(names(y),fields),atol=1e-9,rtol=1e-12)
}
for (file in c("site_by_chr.tsv.gz","site_pools.tsv.gz","site_results.tsv")) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,"results",file))
  key <- intersect(c("chrom","panel","window","support","mark","sample_id","metric"),names(y))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  values <- setdiff(names(y),c(key,fields))
  checks[[file]] <- compare_tables(x,y,file,key,values,atol=1e-9,rtol=if(file=="site_by_chr.tsv.gz") 1e-12 else 1e-9)
  if (file=="site_results.tsv") {
    signs <- function(x) data.frame(x[key],sign(x[values]))
    checks$signs <- compare_tables(signs(x),signs(y),"directions",key)
  }
}
save_comparison(do.call(rbind,checks),"verification/external/52ef.tsv")
