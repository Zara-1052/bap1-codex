# 51_dyads/section_51e_paired_odds.R
# Are changes in the relative abundance of H and M similar at a
# summit and its flanks? Can a different batch predict the center?
# Unit: within-position products averaged by locus.
# Inputs: 51c pooled matrices, 51d independent share calculation.
# Outputs: 51_dyads/tables/odds{,_windows,_pairs,_transfer}.tsv.
# Working directory: research/R
# Rscript 51_dyads/section_51e_paired_odds.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("51_dyads/contrasts.R")
source("51_dyads/relative.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
sets <- get_all_moments(file.path(tables,"pooled_moments.rds"))

# 1. In paired_odds, MH denotes reference M times test H at the
# same CpG, averaged over all separate library choices. A positive
# log2(MH/HM) favors relative enrichment of 5hmCG in the test group.
loss <- sets[["atac_loss core all"]]
z <- paired_odds(loss$gram$site,9:12,13:16)
print(head(z))
print(genomic_interval(z[,"logOR"]))
estimates <- list()
for (set in sets) for (contrast in names(comparisons)) {
  a <- comparisons[[contrast]][[1]]
  b <- comparisons[[contrast]][[2]]
  values <- paired_odds(set$gram$site,a,b)
  estimates[[length(estimates)+1L]] <- data.frame(set$header,contrast,interval_row(values))
}
odds <- bind_rows(estimates)
share <- read.delim(file.path(tables,"share_dyads.tsv"))
compare <- inner_join(odds,share,by=c("panel","window","contrast"),relationship="one-to-one")
stopifnot(nrow(compare)==nrow(odds),max(abs(compare$share-compare$value))<1e-7)

# 2. Compare the center to the flank over the same chromosome
# omissions. Also compute all library pairs, marking the four matched
# sex and batch or suffix comparisons. The P12 suffix is a diagnostic.
matched_summary <- function(x) {
  values <- c("core","flank","logOR","weighted_logOR","share")
  selected <- x[x$matched,]
  stopifnot(nrow(selected)==4)
  columns <- lapply(values,function(key) {
    y <- selected[[key]]
    half <- qt(.975,3)*sd(y)/2
    setNames(c(mean(y),mean(y)-half,mean(y)+half,min(y),max(y)),
          paste0(key,c("_paired","_p_lo","_p_hi","_pair_min","_pair_max")))
  })
  as.data.frame(as.list(unlist(columns)))
}
locations <- paired_windows(sets)
metrics <- c("logOR","weighted_logOR","share")
windows <- pairs_list <- held <- list()
for (panel in names(locations)) {
  site <- locations[[panel]]
  core <- site$core$gram$site
  flank <- site$flank$gram$site
  for (contrast in names(comparisons)) {
    a <- comparisons[[contrast]][[1]]
    b <- comparisons[[contrast]][[2]]
    center <- paired_odds(core,a,b)
    outside <- paired_odds(flank,a,b)
    delta <- center[,metrics]-outside[,metrics]
    key <- data.frame(panel,contrast,n_core=site$core$header$n,n_flank=site$flank$header$n)
    pair <- list()
    for (i in a) for (j in b) {
      first <- paired_odds(core[,,1,drop=FALSE],i,j)
      second <- paired_odds(flank[,,1,drop=FALSE],i,j)
      gap <- first[1,metrics]-second[1,metrics]
      pair[[length(pair)+1L]] <- data.frame(key,control=pools$sample_id[i],test=pools$sample_id[j],
           matched=(i-1)%%4==(j-1)%%4,core=first[1,"logOR"],flank=second[1,"logOR"],as.list(gap))
    }
    label <- paste(panel,contrast)
    pairs_list[[label]] <- bind_rows(pair)
    windows[[label]] <- data.frame(key,interval_row(delta),matched_summary(pairs_list[[label]]))
  }

  # 3. Learn the flank shift in one batch. Apply it to the opposing
  # products measured in the other batch's center. The discrepancy
  # uses the full typed-product denominator and is in points.
  for (train in 1:2) {
    a <- 9:12
    b <- 13:16
    use <- pools$batch[a]==train
    test <- paired_odds(core,a[!use],b[!use])
    offset <- paired_odds(flank,a[use],b[use])[,"logOR"]
    residual <- 100*(test[,"MH"]-test[,"HM"]*2^offset)/test[,"SS"]
    results <- cbind(core=test[,"logOR"],flank=offset,gap=test[,"logOR"]-offset,
                     raw=test[,"share"],discrepancy=residual)
    held[[paste(panel,train)]] <- data.frame(panel,contrast="adult",n_core=site$core$header$n,
         n_flank=site$flank$header$n,training_flank_batch=train,interval_row(results))
  }
}
difference <- bind_rows(windows)
print(filter(difference,contrast=="adult") %>%
      dplyr::select(panel,n_core,n_flank,logOR,logOR_lo,logOR_hi,logOR_paired,share))
write_precise(odds,file.path(tables,"odds.tsv"),11)
write_precise(difference,file.path(tables,"odds_windows.tsv"),11)
write_precise(bind_rows(pairs_list),file.path(tables,"odds_pairs.tsv"),11)
write_precise(bind_rows(held),file.path(tables,"odds_transfer.tsv"),11)
cat("Odds transfers, profile comparisons and all pairs in",tables,"\n")
