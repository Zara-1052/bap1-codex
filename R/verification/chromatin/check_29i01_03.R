source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_regions/tile_sources.R")
out <- regional_root
# Two public correlations use a binary32 cap followed by double
# sample covariances over up to 2.3 million rows. Cross-product
# order can differ. Allow 5e-11 in correlations, with exact ties
# and source identities. Track means must match as stored floats.
name <- "regional_input_agreement.tsv"
a <- new(name)
b <- old(name)
compare_tables("29i01_inputs",a,b,c("first","second"),c("rho_raw","rho_diff"),atol=5e-11,
               thresholds=list(rho_raw=0,rho_diff=0))
name <- "regional_input_sources.tsv"
compare_tables("29i02_inputs",new(name),old(name),c("gsm","run","original"))
print(new("regional_input_totals.tsv"))
for (name in c("regional_grid.tsv.gz","regional_grid_coverage.tsv","regional_reference.tsv")) {
  keys <- switch(name,"regional_grid.tsv.gz"="landmark","regional_grid_coverage.tsv"=c("chrom","where","region"),
                   "regional_reference.tsv"=c("chrom","gsm"))
  a <- new(name)
  b <- old(name)
  if ("landmark" %in% keys) stopifnot(identical(a$landmark,b$landmark))
  continuous <- if ("gsm" %in% keys) "median" else character()
  compare_tables(paste0("29i03_",sub("[.].*$","",name)),a,b,keys,continuous,atol=2e-13)
}
manifest <- new("regional_grid_files.tsv")
files <- old("regional_grid_files.tsv")
stopifnot(identical(manifest$chrom,files$chrom),identical(manifest$rows,files$rows))
for (i in seq_len(nrow(manifest))) {
  chr <- manifest$chrom[i]
  p <- file.path(out,"grid",manifest$path[i])
  original <- file.path(retained,"regional",paste0(chr,".parquet"))
  stopifnot(file.size(p)==manifest$bytes[i],fingerprint(p)==manifest$sha256[i],
            file.size(original)==files$bytes[i],fingerprint(original)==files$sha256[i])
  x <- readRDS(p)
  y <- as.data.table(read_parquet(original))
  stopifnot(nrow(x)==manifest$rows[i],identical(x$row,as.integer(y$row)),identical(names(x),names(y)))
  compare_tables(paste0("29i03_grid_",chr),x,y,c("row","range","side"))
}
cat(sum(manifest$rows),"rows with",length(lab_tracks)+length(public_signals),"track means\n")
print(new("direct_region_sums.tsv")[,.(n=sum(n),error=max(error))])
