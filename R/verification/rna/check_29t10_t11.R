# Rscript verification/rna/check_29t10_t11.R
# Require exact chromosome, interval, library, mask membership and gene
# count fields. Decimal bins, base summaries and signal transformations
# permit 1e-12 absolute + 1e-11 relative for arithmetic and text parsing.
source("verification/rna/takei_checks.R")
stored <- fread(file.path(panel_source,"takei_core_products.tsv"))
tiles <- fread(file.path(panel_source,"takei_core_inputs.tsv"))
fresh <- fread(file.path(transfer,"input_tiles.tsv"))
trace <- fread(file.path(takei_replay,"tiles/membership.tsv"))
bins <- readRDS(file.path(image_data,"bins.rds"))
stopifnot(identical(fresh$chrom,tiles$chrom),identical(tiles$chrom,trace$chrom),
          all(fresh$n==tiles$n),all(fresh$used==tiles$used))
membership <- list()
for (i in seq_len(nrow(tiles))) {
  chr <- tiles$chrom[i]
  x <- readRDS(file.path(transfer,paste0(chr,"_tiles.rds")))
  j <- match(x$bin_id,bins[chrom==chr,bin_id])-1L
  membership[[i]] <- data.table(chrom=chr,rows=nrow(x),retained=sum(x$clean),
     source=digest_file(tiles$file[i])==tiles$sha[i],new=digest_file(fresh$path[i])==fresh$sha256[i],
     positions=id_hash(x$tile)==trace$tile_sha[i],bins=id_hash(j)==trace$bin_sha[i],
     mask=id_hash(x$clean)==trace$keep_sha[i])
}
keys <- rbindlist(membership)
write_precise(keys,"verification/rna/29t10_tiles.tsv")
print(keys)
stopifnot(all(keys$source & keys$new & keys$positions & keys$bins & keys$mask))
checks <- list()
for (i in seq_len(nrow(stored))) {
  file <- stored$path[i]
  stopifnot(digest_file(file)==stored$sha256[i],file.size(file)==stored$bytes[i])
  name <- sub(".parquet$","",basename(file))
  prior <- read_parquet(file)
  rebuilt <- readRDS(file.path(transfer,paste0(name,".rds")))
  stopifnot(identical(prior$bin_id,rebuilt$bin_id),identical(names(prior),names(rebuilt)))
  checks[[name]] <- compare_sheet(as.data.frame(rebuilt),prior,name,atol=1e-12,rtol=1e-11)
}
reported <- fread(file.path(panel_source,"takei_regional.tsv.gz"),na.strings="NA")
current <- readRDS(file.path(transfer,"laboratory.rds"))
checks$reported <- compare_sheet(as.data.frame(current),as.data.frame(reported),"regional",atol=1e-12,rtol=1e-11)
result <- do.call(rbind,unname(checks))
write_checks(result,"verification/rna/29t10_t11.tsv")
