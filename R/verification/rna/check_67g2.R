# From research/R after replay_67_blocks.py   Rscript verification/rna/check_67g2.R
source("verification/rna/snp_checks.R")
path <- "67_snp_blocks/from_scores"
scores <- read67("dosage_paths.tsv.gz",path)
windows <- read67("windows.tsv.gz",reference67)
blocks <- readRDS(file.path(path,"blocks_unrounded.rds"))
observed <- read67("blocks.tsv",path)
prior <- read67("blocks.tsv",reference67)
expected <- read67("conditional.tsv","verification/rna/iterations/67_blocks")
checks <- list(path=compare_sheet(scores,windows[names(scores)],"rounded likelihood segmentation",atol=0,rtol=0),
               conditional=compare_sheet(blocks,expected,"aggregation from identical rounded inputs"))
# Record the exact difference against the reported block file. It
# aggregated pre-rounding window values which cannot be recovered
# from the four-digit export. Do not relabel this direct test as passed.
strict <- compare_sheet(observed,prior,"archived versus rounded window sums",atol=0,rtol=0)
print(strict[!strict$pass,c("field","outside","max_abs","largest_key")])
write_precise(strict,"verification/rna/67g2_direct.tsv")
key <- c("lib","chrom","start_mb","end_mb","n_windows","state","main_donor","donors")
stopifnot(all(strict$pass[strict$field %in% key]))
changed <- do.call(rbind,lapply(strict$field[!strict$pass],function(field) {
  i <- which(observed[[field]]!=prior[[field]])
  data.frame(observed[i,key[1:4]],field=field,rounded_window=observed[[field]][i],
             archived=prior[[field]][i],row.names=NULL)
}))
write_precise(changed,"verification/rna/67g2_changes.tsv")
old <- read67("blocks.tsv","verification/rna/iterations/67g2_initial")
cat(sum(old$donors!=observed$donors),"displayed donor lists changed after descending tie-order replay\n")
write_checks(do.call(rbind,checks),"verification/rna/67g2.tsv")
