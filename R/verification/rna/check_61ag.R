# From research/R in mariner_env after replay_61ag.py   Rscript verification/rna/check_61ag.R
source("verification/rna/state_tables.R")
order <- read61("reassigned_indices.rds")
archived <- read_npz("verification/rna/61ag_order.npz")$assignment
stopifnot(all(order==archived),identical(dim(order),dim(archived)))
cat(length(order),"recipient assignments identical including trial zero\n")
profiles <- read61("reassigned_profiles.rds")
expected <- read.delim("verification/rna/61ag_profiles.tsv")
ids <- paste(expected$sex,expected$state,expected$rule,sep="/")
expected$current <- vapply(ids,function(id) {
  bytes <- writeBin(as.numeric(profiles[[id]]),raw(),size=8L,endian="little")
  digest::digest(bytes,algo="sha256",serialize=FALSE)
},"")
expected$identical <- expected$current==expected$sha256
write.table(expected,"verification/rna/61ag_digests.tsv",quote=FALSE,row.names=FALSE,sep="\t")
print(table(expected$identical))
stopifnot(all(expected$identical))
write_checks(check61("reassigned_cells.tsv.gz"),"verification/rna/61ag.tsv")
