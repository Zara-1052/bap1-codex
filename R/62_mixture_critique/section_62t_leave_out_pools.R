# 62_mixture_critique/section_62t_leave_out_pools.R
# Would KR still lose more total modified CG if an adult pair or batch
# played no role in either screening or measurement?
# Unit    One 500 bp window in a held-out pair, under one P12 control selection.
# Inputs  45a full DNA tiles, 55f pooled marker calls and depths, 62a libraries.
# Outputs 62_mixture_critique/tables/rescreen_{pools,windows}.tsv, rescreen_{grid,matches}.rds.
# From research/R run   Rscript 62_mixture_critique/section_62t_leave_out_pools.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/pool_rescreen.R")
collections <- "55_regulatory/collections"
libraries <- read.delim(file.path(out,"libraries.tsv"))
adult <- libraries %>% filter(stage=="adult",condition=="control") %>%
  mutate(pair=paste0(toupper(substr(sex,1,1)),batch),test=offset+1L)
stopifnot(identical(adult$pair,pool_names),all(libraries$condition[adult$test+4L]=="mutant"),
          all(libraries$sex[adult$test+4L]==adult$sex),all(libraries$batch[adult$test+4L]==adult$batch))

# 1. Keep the original design for the baseline. For instance F1 is
# evaluated after screening on F2 and M2. Omitting F2 leaves M1 and M2
# to screen F1. Omitting batch 2 leaves just M1 to screen F1.
assignments <- list()
for (exclude in c("none",pool_names,"B1","B2")) {
  removed <- pool_names[pool_names==exclude | paste0("B",adult_batch)==exclude]
  retained <- setdiff(pool_names,removed)
  for (pair in retained) {
    train <- setdiff(retained,pair)
    if (exclude=="none") train <- train[adult_batch[train]!=adult_batch[pair]]
    stopifnot(!length(intersect(train,c(pair,removed))),length(train) %in% 1:2)
    test <- adult$test[match(pair,adult$pair)]
    screening <- adult$test[match(train,adult$pair)]
    assignments[[length(assignments)+1L]] <- data.frame(
      exclude,source=pair,discovery=paste(train,collapse=","),P12=1:2,
      early_F=1:2,early_M=3:4,adult_first=screening[1],adult_second=screening[2],
      test_control=test,test_mutant=test+4L)
  }
}
plan <- bind_rows(assignments) %>% mutate(id=row_number(),screen=paste(P12,discovery,sep="_"))
stopifnot(nrow(plan)==40L,!anyDuplicated(plan[c("exclude","source","P12")]),
          all(libraries$condition[1:4]=="control"),all(libraries$stage[1:4]=="P12"),
          all(libraries$rep[1:4]==c(1,2,1,2)))
print(plan %>% filter(source=="F1"))
write_precise(plan,file.path(out,"rescreen_pools.tsv"))

# 2. A deletion may recruit gains from outside the old candidate file.
# Keep the fixed coverage mask and both historical marker thresholds.
x <- pool_windows(collections)
pooled <- read_responses(x,"pooled","main")$flags
both <- pooled[,"k4"] & pooled[,"ring"]
loss <- pooled[,"ac"]
x$KR <- both & !loss
x$Ac <- loss & !both
print(table(KR_call=both,Ac_call=loss))
grid <- x[c("chrom","start","n","KR","Ac")]
saveRDS(grid,file.path(out,"rescreen_grid.rds"))

# 3. Label gains on a mean change of at least 20 points, retaining the
# compact tile values used at selection. In KR and Ac, group these
# controls in 10 point total and 5 point hydroxymethylation bins.
# In every stratum give each arm the smaller of the two counts.
first <- pool_screen(x,early=c(1,3),adult=c(10,12))
matched <- balance_pools(first,x$KR)
example <- which(matched$weight>0 & matched$KR)[1]
i <- matched$index[example]
print(cbind(x[i,c("chrom","start","n","KR","Ac")],first$levels[example,],
            stratum=matched$strata[example],weight=matched$weight[example]))
print(matched$frequency[matched$strata[example],])
print(response_difference(x,matched,plan$test_control[1]))

# 4. A control combination used in several assignments gets the same
# labels and weights. Store the exact grid row of every gain, candidate
# and exclusion, and link them to the held-out observations via screen.
matches <- list()
for (screen in unique(plan$screen)) {
  job <- plan[match(screen,plan$screen),]
  early <- c(job$early_F,job$early_M)
  adults <- na.omit(c(job$adult_first,job$adult_second))
  selected <- pool_screen(x,early,adults)
  matches[[screen]] <- balance_pools(selected,x$KR)
  cat(screen,length(selected$gain),"gains,",length(selected$index),"nominated,",
      sum(matches[[screen]]$weight>0),"positive weights\n")
}
saveRDS(matches,file.path(out,"rescreen_matches.rds"))
effects <- lapply(seq_len(nrow(plan)),function(i) {
  job <- plan[i,]
  response_difference(x,matches[[job$screen]],job$test_control)
})
windows <- bind_cols(plan[c("exclude","source","discovery","P12")],bind_rows(effects))
print(windows %>% group_by(exclude) %>%
        summarise(across(c(normal_gain,KR_T,Ac_T,diff_T,diff_C_T,diff_C_H),mean)))
write_precise(windows,file.path(out,"rescreen_windows.tsv"))
cat("Saved",nrow(windows),"measurements using",length(matches),"screening combinations in",out,"\n")
