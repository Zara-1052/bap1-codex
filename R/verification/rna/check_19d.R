# From research/R in mariner_env run   Rscript verification/rna/check_19d.R
source("verification/rna/check_table.R")
source("shared/formats.R")
source("19_long_genes/regions.R")
out <- "19_long_genes/tables"
ref <- "../investigations/long_genes/results"
nuclear <- "../investigations/nuclear/results"
prior <- "/data2/codex/work/retained/long_genes"
checks <- list()
for (tag in c("lab100","lab25","public_unmasked","public_extended")) {
  cat(tag,"\n")
  x <- readRDS(file.path(out,paste0(tag,"_contacts.rds")))
  y <- read_parquet(file.path(prior,paste0(tag,".parquet")))
  stopifnot(!anyDuplicated(x[c("gid","part","sample")]))
  checks[[tag]] <- compare_sheet(x,y,tag,exact = c("covered_bp","frac"))
  file <- paste0(tag,"_counts.tsv.gz")
  checks[[file]] <- compare_sheet(file.path(out,file),file.path(ref,file),file)
  if (tag == "public_extended") next
  measured <- read_long(file.path(out,paste0(tag,"_transcript_unions.tsv")))
  previous <- subset(read_long(file.path(nuclear,paste0(tag,"_enrichment.tsv.gz"))),omit == "none")
  previous$source <- sub("_tx_","_",previous$source,fixed = TRUE)
  previous <- previous[previous$source %in% contact_panels & previous$target %in% c("enh","gene"), ]
  key <- c("sample","source","target","scale")
  previous <- previous[c(key,"obs","unif_exp","cond_exp")]
  checks[[paste0(tag,"_union")]] <- compare_sheet(measured[names(previous)],previous,paste0(tag,"_union"),key)
  joined <- merge(measured,previous,by = key,suffixes = c("",".old"))
  relative <- vapply(c("obs","unif_exp","cond_exp"),function(field) {
    expected <- joined[[paste0(field,".old")]]
    abs(joined[[field]]-expected)/expected
  },numeric(nrow(joined)))
  archive <- read_long(file.path(ref,paste0(tag,"_verified.tsv")))
  current <- data.frame(joined[c(key,"covered_bp")],max_rel_err = apply(relative,1,max))
  stopifnot(max(current$max_rel_err) < 1e-8)
  checks[[paste0(tag,"_verified")]] <- compare_sheet(current,archive,paste0(tag,"_verified"),key)
}
write_checks(do.call(rbind,checks),"verification/rna/19d.tsv")
