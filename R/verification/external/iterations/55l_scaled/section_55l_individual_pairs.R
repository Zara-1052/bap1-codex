# 55_regulatory/section_55l_individual_pairs.R
# How often does a one-to-one comparison show both predicted DNA signs?
# Unit: one disjoint KR–Ac pair on the same chromosome and one held-out sex.
# Inputs: 55h unrounded calls, 45ae sequence and seven-week data, 45a pool labels.
# Outputs: 55_regulatory/audit/{pairs.tsv.gz,pair_assignments.tsv,pair_results.tsv,
# pair_support.tsv,pair_details.rds,unpaired.tsv.gz}.
# Working directory: research/R
# Rscript 55_regulatory/section_55l_individual_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/pair_windows.R")
audit <- "55_regulatory/audit"
modes <- c("chemistry","with_gc_n","with_He7")
data.table::setDTthreads(1L)
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
x <- audit_data(audit)
panel <- pair_profile(x)

# 1. Try the four five-point calipers on chromosome 1. Even an eligible
# window can lose its best counterpart when matching without replacement.
screen11 <- paired_screen(panel,libraries,1,1)
example <- assign_pairs(filter(screen11,chrom=="chr1"),"chemistry")
print(example$support)
print(head(example$pairs))
print(head(pair_changes(screen11,example$pairs)[c("P12T","adultT","adult_KR","adult_Ac",
      "rate_both_expected_0_joint","rate_both_expected_0_order")]))

# 2. Consider all chromosomes, then add GC and CpG count calipers
# or require similar WGBS and TAB profiles in independent animals.
# Preserve every unmatched ID and separate lack of He coverage.
pairs <- support <- unmatched <- records <- summaries <- details <- list()
for (mode in modes) {
  omissions <- list()
  for (e in 1:2) for (a in 1:2) {
    screen <- paste0(e,a)
    key <- paste(mode,screen)
    candidates <- paired_screen(panel,libraries,e,a)
    eligible <- mode!="with_He7" | candidates$external_n>=3
    t <- candidates[eligible, ]
    by_chr <- lapply(autosomes,function(chr) assign_pairs(t[t$chrom==chr, ],mode))
    matched <- bind_rows(lapply(by_chr,"[[","pairs"))
    support[[key]] <- data.frame(mode,screen,bind_rows(lapply(by_chr,"[[","support")))
    pairs[[key]] <- data.frame(matched,mode,screen)
    selected <- candidates$site %in% c(matched$KR,matched$Ac)
    unmatched[[key]] <- data.frame(mode,screen,site=candidates$site[!selected],
        KR=candidates$flag_both[!selected],reason=ifelse(eligible[!selected],"unpaired","He coverage"))
    y <- pair_changes(t,matched)
    stopifnot(length(unique(y$chrom))==19)
    details[[key]] <- y

    # 3. Each pair contributes once. Subtract groups within pairs before
    # comparing age changes. Count support for both signs separately
    # from observing just a lower value in the first arm.
    values <- as.matrix(select(y,-chrom))
    totals <- jack_totals(rowsum(cbind(1,values),match(y$chrom,autosomes)))
    estimates <- totals[,-1]/totals[,1]
    omissions[[screen]] <- estimates
    events <- ifelse(startsWith(colnames(values),"rate_"),totals[1,-1],NA_real_)
    records[[key]] <- data.frame(mode,screen,eligible_KR=sum(t$flag_both),eligible_Ac=sum(!t$flag_both),
          pairs=nrow(matched),measure=colnames(values),value=estimates[1, ],events,row.names=NULL)
    cat(mode,screen,nrow(matched),"pairs\n")
  }
  stats <- fold_interval(omissions)
  summaries[[mode]] <- data.frame(mode,measure=stats$measure,estimate=stats$value,lo=stats$lo,hi=stats$hi)
}
results <- bind_rows(summaries)
print(filter(results,measure %in% c("adult_contrast","rate_both_expected_0_joint","rate_both_expected_0_order")))
write_precise(results,file.path(audit,"pair_results.tsv"))
write_precise(bind_rows(records),file.path(audit,"pair_assignments.tsv"))
write_precise(bind_rows(pairs),file.path(audit,"pairs.tsv.gz"))
write_precise(bind_rows(support),file.path(audit,"pair_support.tsv"))
write_precise(bind_rows(unmatched),file.path(audit,"unpaired.tsv.gz"))
saveRDS(details,file.path(audit,"pair_details.rds"))
cat("Saved one-to-one matches in",audit,"\n")
