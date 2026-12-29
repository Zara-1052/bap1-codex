source("verification/chromatin/discussion/check_display.R")

base <- "../reviews/opus_audit/align_filters/verify/results/harness"
records <- read_source(file.path(tables,"diffbind_sites.tsv.gz"))
key <- c("seqnames","start","end")
pairs <- data.frame(comparison=c("P12_fragment","RING1B_dedup","RING1B_fragment","RING1B_both"),
    standard=c("p12_sumTRUE_q15",rep("ring1b_sumTRUE_q15",3)),
    alternate=c("p12_sumFALSE_q15","ring1b_sumTRUE_q15_dedup","ring1b_sumFALSE_q15","ring1b_sumFALSE_q15_dedup"))
fetch <- function(id) {
  x <- read_source(file.path(base,paste0(id,"_report.tsv.gz")))
  x[,.(seqnames,start,end,width,Fold,FDR,called=is.finite(FDR) & FDR<.05)]
}
for (i in seq_len(nrow(pairs))) {
  tag <- pairs$comparison[i]
  old <- merge(fetch(pairs$standard[i]),fetch(pairs$alternate[i]),by=c(key,"width"),
               suffixes=c("_original","_new"),all=TRUE)
  x <- records[comparison==tag]
  # Same rules as 91k, exact keys, signs and calls. Relative tolerance
  # 1e-10 for independent local dispersion fits, including very small q.
  probabilities <- c("FDR_original","FDR_new")
  fields <- setdiff(names(old),probabilities)
  compare_tables(paste0("97c17_",tag),x[,..fields],old[,..fields],key,
       c("Fold_original","Fold_new"),atol=1e-13,rtol=1e-10,
       thresholds=list(Fold_original=0,Fold_new=0))
  fields <- c(key,probabilities)
  compare_tables(paste0("97c17_",tag,"_q"),x[,..fields],old[,..fields],key,probabilities,rtol=1e-10,
       thresholds=list(FDR_original=.05,FDR_new=.05))
}
d <- fresh("diffbind_changes")
a <- d[comparison=="P12_fragment"]
b <- d[comparison=="RING1B_dedup"]
p <- "diffbind_changes.tsv"
comment <- "Logical summits=TRUE. The 39,337 original P12 intervals have varying widths, none 401 bp."
cells <- list(
 claim("A28","P12 mate calls","2,838",a$before,-1,p,"sites",comment),
 claim("A28","P12 fragment calls","2,044",a$after,-1,p,"sites"),
 claim("A28","P12 fragment increases","1,884",a$up,-1,p,"sites"),
 claim("A28","P12 fragment decreases","160",a$down,-1,p,"sites"),
 claim("A28","RING1B before deduplication","1,850",b$before,-1,p,"sites"),
 claim("A28","RING1B after deduplication","1,310",b$after,-1,p,"sites",
    "Read counting in both. Deduplication with fragment counting gives 1,013."))
save_checks("97c17",do.call(rbind,cells))

