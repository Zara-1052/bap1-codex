# 51_dyads/section_51i1_composition_weights.R
# Do gains in total modification favor positions rich in 5hmCG?
# Unit: one occurrence of a common CpG in an eligible window.
# Inputs: 01 common-site fractions and 51a regions.
# Outputs: 51_dyads/tables/composition_moments.{tsv.gz,rds} and
# distinct_pool_checks.tsv. Working directory: research/R
# Rscript 51_dyads/section_51i1_composition_weights.R

source("51_dyads/positions.R")
source("51_dyads/composition.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
panels <- readRDS(file.path(tables,"panels.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
selected <- c("genes","grid","P20_Q1","P20_Q5","atac_gain","atac_loss","atac_other","ub_gain","ub_other",
      "ub_loss","ring_gain","ring_loss","ac_loss","ac_gain","me3_gain","me3_loss","frank_Late","frank_Early","frank_Both")
panels <- panels[intersect(names(panels),selected)]
splits <- c("batch","sex","diagonal","all","drop_F1","drop_F2","drop_M1","drop_M2")
measures <- c("A","B","ctrl_A","mut_A","ctrl_B","mut_B")
weighting <- c("plain","ctrl","mut","both")
data.table::setDTthreads(1L)

# 1. Take one autosome at a time. Fractions here range from zero to
# one, apart from last-place rounding in a sum of two typed rates.
# Every 2,000th position is checked with all 144 pool assignments.
measure <- function(chr) {
  grid <- common_grid(chr)
  H <- grid$value[,seq(18,32,2)]/100
  S <- grid$value[,seq(17,31,2)]/100+H
  positions <- seq(1,nrow(S),by=2000)
  a <- S[positions,]
  h <- H[positions,]
  direct <- enumerate_pairs(a,h)
  formula <- composition_terms(a,h,"all")
  err <- abs(direct-formula)
  stopifnot(all(err<=1e-10+1e-9*abs(direct)))
  audit <- data.frame(chrom=chr,sites=length(positions),assignments=144,values=length(err),max_abs=max(err))

  # 2. Weight each occurrence by the reciprocal of the site's panel
  # count within that locus. A locus contributes zero if unmeasured.
  sets <- list()
  for (panel in names(panels)) {
    region <- panels[[panel]]
    region <- region[region$chrom==chr,]
    for (window in zone_names(region)) {
      x <- site_windows(grid$pos,region,window)
      weight <- 1/x$n[x$region]
      n <- sum(x$n>0)
      stopifnot(abs(sum(weight)-n)<1e-8)
      sets[[paste(panel,window)]] <- list(panel=panel,window=window,index=x$index,weight=weight,n=n)
    }
  }
  # 3. Reuse the per-site products across panels, preserving both
  # ordered assignments of each repeated factor. Save the six terms
  # separately so all later ratios can be inspected.
  totals <- list()
  for (split in splits) {
    values <- composition_terms(S,H,split)
    for (set in sets) {
      sums <- drop(crossprod(set$weight,values[set$index,,drop=FALSE]))
      block <- matrix(sums,ncol=6,byrow=TRUE,dimnames=list(NULL,measures))
      totals[[length(totals)+1L]] <- data.frame(chrom=chr,panel=set$panel,window=set$window,
           weight=weighting,split,n=set$n,sites=length(set$index),block)
    }
  }
  cat(chr,nrow(S),"dyads, max direct error",max(err),"\n")
  list(sums=do.call(rbind,totals),checks=audit)
}
effects <- parallel::mclapply(autosomes,measure,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(effects,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",effects[[bad[1]]])
totals <- do.call(rbind,lapply(effects,"[[","sums"))
print(head(totals))
saveRDS(totals,file.path(tables,"composition_moments.rds"))
write_precise(totals,file.path(tables,"composition_moments.tsv.gz"),14)
write_precise(do.call(rbind,lapply(effects,"[[","checks")),file.path(tables,"distinct_pool_checks.tsv"))
cat("Distinct-pool moments in",tables,"\n")
