# Rscript verification/external/check_54c.R
# Context sums are sums of fractions or percentages. Require exact
# identities, counts, missingness and 1e-12 relative within chromosome.
# The released genome aggregates have 10 digits. Allow 5.1e-10 relative.
source("verification/external/sequence_moments.R")
root <- "54_tissue"
compare_moments("tissue","54c",root)
original <- "../investigations/sequence/results"
files <- read_tsv(file.path(original,"tissue_files.tsv"))
checks <- list()
for (i in seq_len(nrow(files))) {
  chr <- files$chrom[i]
  path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence/tissue",
                    paste0(chr,"_by_context.parquet"))
  stopifnot(digest::digest(file=path,algo="sha256")==files$grouped[i])
  observed <- readRDS(file.path(root,"contexts",paste0(chr,".rds")))
  target <- read_parquet(path)
  value <- grep("^GSM",names(target),value=TRUE)
  checks[[chr]] <- compare_tables(observed,target,chr,c("panel","context_id"),value,rtol=1e-12)
}
for (tag in c("gu_autosomes","gu_genomic_contexts")) {
  context <- tag=="gu_genomic_contexts"
  file <- paste0(tag,if (context) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(root,"tables",file))
  y <- read_tsv(file.path(original,file))
  checks[[tag]] <- compare_tables(x,y,tag,if (context) c("panel","context_id") else "gsm",
    if (context) value else c("source_sum","kept_sum","mean_published","common_evo_grid"),
    rtol=if (context) 5.1e-10 else 1e-13)
}
save_comparison(do.call(rbind,checks),"verification/external/54c_contexts.tsv")
