# Rscript verification/external/check_51p.R
# Direct paths compute changes before products. Allow 1e-10 absolute
# per locus (addition in R vs NumPy) and one last step in 14 digits.
# Test the source comparison at its recorded 1e-7 + 1e-8 relative.
source("verification/core/compare.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/dyads/direct")
direct <- read_tsv(file.path(tables,"direct_inputs.tsv"))
checks <- list()
for (i in seq_len(nrow(direct))) {
  chr <- direct$chrom[i]
  source <- file.path(packed,paste0(chr,".tsv.gz"))
  next_file <- file.path("51_dyads/direct",paste0(chr,".tsv.gz"))
  stopifnot(digest::digest(file=source,algo="sha256")==readLines(sub("[.]gz$",".sha256",source),warn=FALSE),
            digest::digest(file=next_file,algo="sha256")==direct$sha256[i])
  x <- read_tsv(next_file)
  y <- read_tsv(source)
  columns <- names(y)[7:ncol(y)]
  key <- c("panel","chrom","start","end","window")
  checks[[chr]] <- compare_tables(x,y,chr,key,columns,atol=1e-10,rtol=1e-13)
}
d <- read_tsv(file.path(tables,"direct_products.tsv"))
values <- read_tsv(file.path(tables,"fractions_products.tsv.gz"))
key <- c("panel","window","series","split","component","n","n_site")
y <- merge(d,values[c(key,"MH")],by=key)
stopifnot(nrow(y)==nrow(d))
names(y)[names(y)=="MH"] <- "table"
y$error <- y$direct-y$table
stopifnot(all(abs(y$error)<=1e-7+1e-8*abs(y$table)))
write_precise(y,"verification/external/51p_products.tsv")
checks$direct <- compare_tables(y,"../reviews/dyads/product_check.tsv","direct_products",key,
                                c("direct","table","error"),atol=1e-8,rtol=1e-9)
save_comparison(do.call(rbind,checks),"verification/external/51p.tsv")
