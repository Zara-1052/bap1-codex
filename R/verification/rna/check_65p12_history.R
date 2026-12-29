# From research/R   Rscript verification/rna/check_65p12_history.R
# The stopped part 3 concatenated sampled chromosome records before
# estimating the OR. The source of that attempt was not preserved.
# Recreate that operation for all 24,000 effects using individual
# category codes. Check it against the vectorized, completed release.
source("verification/rna/meth_panel_checks.R")
peaks <- read_panel_file("gst_states.rds")
draws <- read_panel_file("gene_bootstrap.rds")$draws
reference <- read_panel_file("peak_odds_inputs.rds")$original$intervals
checks <- list()
summaries <- list()
for (j in 1:3) for (i in 1:2) for (k in 1:2) {
  flag <- list(peaks$pc_broad,peaks$pc_strict,peaks$H3K27me3)[[j]]
  case <- peaks$mecp2_class==c("MeCP2 Down","MeCP2 Up")[i]
  comp <- peaks$mecp2_class=="Not Significant" & (k==1L | peaks$FDR>=.5)
  use <- (case | comp) & peaks$chr %in% draws$labels
  code <- 1L+2L*as.integer(!case)+as.integer(!flag)
  stopifnot(setequal(code[use],1:4))
  groups <- split(code[use],factor(peaks$chr[use],levels=draws$labels))
  stopifnot(identical(names(groups),draws$labels))
  sampled <- t(apply(draws$index,1,function(which) {
    rows <- unlist(groups[which],use.names=FALSE)
    tabulate(rows,nbins=4L)
  }))
  name <- paste("lab",j,i,k,sep="_")
  target <- reference[[name]]
  expected <- draws$times %*% target$counts
  checks[[paste(name,"categories")]] <- part4(paste(name,"categories"),sampled,expected)
  call_or <- log((1.0*sampled[,1]*sampled[,4])/(1.0*sampled[,2]*sampled[,3]))
  checks[[paste(name,"odds")]] <- part4(paste(name,"odds"),call_or,target$log_or,1e-12)
  summaries[[name]] <- data.frame(comparison=name,peaks=sum(use),repetitions=nrow(sampled),
                                  rows=sum(sampled),outside=sum(sampled!=expected))
  print(summaries[[name]])
}
write_precise(do.call(rbind,summaries),file.path(proof5,"65p12_concatenation.tsv"))
arrays5(checks,"12_history")
