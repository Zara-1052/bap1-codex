# From research/R   Rscript verification/rna/check_67r2.R
source("verification/rna/snp_checks.R")
logs <- readLines("../reviews/opus_redteam/logs/mismatch_bins.log")
old <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/opus/redteam/mism")
out <- "67_snp_blocks/redteam/mism"
current <- read67("read_totals.tsv",out)
ids <- unique(sub("[.]mouse_sub[.]bam .*","",basename(logs)))
stopifnot(setequal(ids,current$lib),setequal(list.files(old,pattern="[.]tsv$"),paste0(ids,".tsv")))
checks <- lapply(seq_len(nrow(current)),function(i) {
  id <- current$lib[i]
  label <- paste0(id,".tsv")
  logged_reads <- as.numeric(sub("^.* reads used ","",logs[grepl(paste0("/",id,".mouse_sub.bam "),logs,fixed=TRUE)]))
  stopifnot(all(logged_reads==current$reads[i]))
  prior <- read67(label,old)
  stopifnot(sum(prior$bases)==current$bases[i],sum(prior$mism)==current$mism[i],current$not_proper[i]==0L)
  compare_sheet(read67(label,out),prior,id,atol=0,rtol=0)
})
print(colSums(current[-1L]))
write_checks(do.call(rbind,checks),"verification/rna/67r2.tsv")
