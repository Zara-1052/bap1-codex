# 29_me1_prediction/section_29mp10_example_counts.R
# Do all associated preparations support the change at each candidate locus?
# Unit    one sample, interval width and fragment rule for each of 139 broad summit records
# Inputs  29mp09 site roster, 29c11–12 fragment data and 29r18 H3K27me3 change and level calls
# Outputs 29_me1_prediction/tables/ paper_site_samples and paper_sites for six histone panels
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp10_example_counts.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- "29_me1_prediction/tables"
d <- fread(file.path(out,"paper_site_candidates.tsv"),dec=".")
assays <- c("adult","early","me1","ac","normal","ub")
rules <- c("map30","unique","mono")
areas <- c("core","local")
precision <- "29_raw/tables/precision"

# 29mp10.1  Inspect all measurements at a candidate before narrowing the set ----
# The core has 401 bp and the local span 4,001 bp. Both
# use a midpoint under the indicated fragment definition.
responses <- function(mark) {
  panel <- fragment_panel(mark,d,paired=mark!="normal")
  s <- panel$key
  n <- nrow(s)%/%2L
  groups <- if (mark=="normal") c("P12","P94") else c("ctrl","mut")
  stopifnot(identical(s$condition,rep(groups,each=n)),all(s$rep==rep(seq_len(n),2L)))
  samples <- list()
  for (rule in rules) for (area in areas) {
    measured <- window_counts(panel,rule,area)
    for (j in seq_len(nrow(s))) {
      stamp <- s[j,.(sample=key,age,condition,rep)]
      samples[[length(samples)+1L]] <- cbind(d[,.(landmark,locus)],mode=rule,area=area,
           stamp,depth=panel$depth[[rule]][j],pairs=measured$raw[,j],cpm=measured$cpm[,j])
    }
  }

  # 29mp10.2  Compare the two genotype or developmental groups ----
  # Use all libraries, reporting separately when every change
  # between any two opposite-group libraries has the same sign.
  cpm <- window_counts(panel,"map30","local")$cpm
  a <- cpm[,seq_len(n)]
  b <- cpm[,n+seq_len(n)]
  x <- copy(d)
  x[,mean_first:=rowMeans(a)]
  x[,mean_second:=rowMeans(b)]
  x[,log_change:=rowMeans(log2(.25+b))-rowMeans(log2(.25+a))]
  x[,all_higher:=apply(b,1L,min)>apply(a,1L,max)]
  x[,all_lower:=apply(b,1L,max)<apply(a,1L,min)]

  # 29mp10.3  Keep unavailable H3K27me3 fits separate from no calls ----
  if (mark %in% c("adult","early")) {
    tests <- fread(file.path(precision,paste0("raw_",mark,"_site_map30.tsv.gz")),dec=".")
    stopifnot(!anyDuplicated(tests$landmark))
    q <- tests[match(d$landmark,landmark)]
    stopifnot(identical(!is.na(q$ctrl_total),d$epi_ac),!anyNA(q$gain[d$candidate]))
    x <- cbind(x,q[,.(ctrl_total,mut_total,logFC,me3_FDR=FDR,fdr_twofold,gain,loss,
                      level,cutoff,endpoint_fdr,below,above,uncertain,untested)])
  }
  list(samples=rbindlist(samples),sites=x)
}
for (mark in assays) {
  observed <- responses(mark)
  print(observed$sites[candidate==TRUE,.(n=.N,average=mean(log_change),higher=sum(all_higher),
                 lower=sum(all_lower)),by=locus])
  write_precise(observed$samples,file.path(out,paste0("paper_site_samples_",mark,".tsv.gz")))
  write_precise(observed$sites,file.path(out,paste0("paper_sites_",mark,".tsv")))
}
cat("Saved six assays over",nrow(d),"candidate and comparison sites in",out,"\n")
