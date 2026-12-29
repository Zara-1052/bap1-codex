# From research/R after replay_65m_tabix.py   Rscript verification/rna/check_65m04.R
source("verification/rna/meth_context_checks.R")
support <- read4("island_tss_testability.tsv")
checks <- list()
for (rule in c("total","classified")) {
  folder <- file.path(capture4,if(rule=="total") "v5" else "v5_classified")
  values <- read4(paste0("islands_tss_",rule,".rds"))
  label <- paste(rule,"v5 summary")
  s <- support[support$rule==rule,]
  s$rule <- NULL
  s$site_count_match_pct <- round(s$site_count_match_pct,2)
  s$untested_pct <- round(s$untested_pct,1)
  s$used_pct <- round(s$used_pct,1)
  test <- read4("v5_island_tss_testability.tsv",folder)
  checks[[label]] <- compare_sheet(s,test,label,"context",atol=0,rtol=0)
  for (ctx in c("islands","tss")) {
    old <- read4(paste0(ctx,"_counts.tsv.gz"),folder)
    d <- values[values$context==ctx,names(old)]
    checks[[paste(rule,ctx)]] <- compare_sheet(d,old,paste(rule,ctx),c("chrom","start","end"),
      exact=names(old),atol=0,rtol=0)
    if (rule=="classified") {
      panel <- region_counts(if(ctx=="islands") "cgi" else ctx)
      meta <- read_meta()
      selected <- subset(d,tested)
      j <- match(paste(selected$chrom,selected$start,selected$end,sep="/"),arm_key(panel))
      stopifnot(!anyNA(j),!anyDuplicated(j))
      for (mark in c("mc","hmc","n")) {
        columns <- paste0(if(mark=="n") "tot" else mark,"_",meta$release_order-1L)
        counts <- as.matrix(selected[columns])
        b <- pool_matrix(panel[j,],mark,meta$sample_id)
        stopifnot(all(counts==b),all(selected$pass_cpg==panel$new_sites[j]))
        cat(ctx,mark,length(b),"independently counted entries identical\n")
      }
    }
  }
}
finish4(checks,"04")
