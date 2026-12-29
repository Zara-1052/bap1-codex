# Rscript verification/external/check_75def.R
# Accumulated chemical-channel fractions use the 74b sum tolerance,
# then 2e-11 percentage points for derived effects or 2e-12 for rho.
# Integer counts, signs, pairing and every missing quantity are exact.
source("verification/core/compare.R")
source("75_shared_regions/region_changes.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
results <- list()
test <- function(file,label,keys,numeric,atol=2e-11,rtol=0)
  compare_tables(file.path(common_tables,file),file.path(old,file),label,keys,numeric,atol,rtol)
key <- c("mode","support","group","window")
site <- read_tsv(file.path(common_tables,"reconciled_by_chrom.tsv.gz"))
results$sums <- test("reconciled_by_chrom.tsv.gz","dyad sums",c("chrom",key),
             setdiff(names(site),c(key,"chrom","common","n")),2e-10,3e-13)
results$dyad <- test("reconciled.tsv.gz","dyad effects",c(key,"signal"),c("value","lo","hi"))
results$pairs <- test("alternate_pairs.tsv","both pair lists",NULL,NULL)
results$tail <- test("alternate_genes.tsv","transfer contrasts",c("fold","group","control","term"),
                      c("strong","weak","difference","lo","hi"))
members <- read_tsv(file.path(common_tables,"transfer_members.tsv.gz"))
for (fold in 0:1) {
  x <- members[members$fold==fold, ]
  rows <- data.frame(id=x$id,group=x$group,strong=x$tail=="strong_loss",weak=x$tail=="weak_loss")
  ref <- read_parquet(paste0("verification/external/iterations/73/fold_",fold,".parquet"))
  results[[paste("tails",fold)]] <- compare_tables(rows,ref,paste("tail memberships",fold))
}
results$parts <- test("composition.tsv.gz","pool and share",
            c("control","support","group","window","source","term"),c("estimate","lo","hi"))
fields <- c("control","support","group","minimum")
s <- test("share_signs.tsv","gene share",fields,c("median_tko","median_bap"),2e-11)
results$sign <- s[s$field!="rho", ]
r <- test("share_signs.tsv","rank correlation",fields,"rho",2e-12)
results$rank <- r[r$field=="rho", ]
save_comparison(do.call(rbind,results),"verification/external/75def.tsv")
