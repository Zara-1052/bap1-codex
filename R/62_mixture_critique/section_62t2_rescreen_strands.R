# 62_mixture_critique/section_62t2_rescreen_strands.R
# Does the DNMT3A slope still decrease when we remove a pair or batch at both steps?
# Unit    One CpG, both strands covered by both assays in the evaluated adult pair.
# Inputs  62t screens and grid, 56a panel, 57a EM, 58c evoC, 53d predictors, 01 donor key.
# Outputs 62_mixture_critique/tables/rescreen_{assignments,sites}.tsv, rescreen.tsv,
#         rescreen_models.rds and rescreen_depth.tsv.gz.
# From research/R run   Rscript 62_mixture_critique/section_62t2_rescreen_strands.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/pool_strands.R")
plan <- read.delim(file.path(out,"rescreen_pools.tsv"))
windows <- read.delim(file.path(out,"rescreen_windows.tsv"))
grid <- readRDS(file.path(out,"rescreen_grid.rds"))
matches <- readRDS(file.path(out,"rescreen_matches.rds"))
data <- paired_strands()
minimums <- c(1L,3L)

# 1. Use just the 0.5% uniform draw. This preserves the opportunity
# to gain even at windows never selected under the full adult design.
sites <- window_membership(data$panel,grid)
unmatched <- sites %>% filter(background,is.na(window))
eligible <- sites %>% filter(background,!is.na(window))
cat(nrow(unmatched),"background CpGs lack an eligible 500 bp window\n")
print(head(unmatched))
cat(nrow(eligible),"CpGs in",n_distinct(eligible$window),"windows\n")
print(data$samples)
write_precise(sites[sites$background,],file.path(out,"rescreen_sites.tsv"))

# 2. The denominator is the smaller classified depth across the two
# strands, the two paired libraries and the two assays. Do this for each
# evaluated pair rather than requiring a common minimum across adults.
depths <- setNames(lapply(pair_keys,function(pair) pair_depth(data,pair)),pair_keys)
coverage <- bind_rows(lapply(pair_keys,function(pair) {
  measured <- depths[[pair]][eligible$site,]
  data.frame(pair,site=eligible$site,measured)
}))
print(coverage %>% group_by(pair) %>%
        summarise(evo1=sum(evo>=1),em1=sum(em>=1),both1=sum(both>=1),both3=sum(both>=3)))
write_precise(coverage,file.path(out,"rescreen_depth.tsv.gz"))

# 3. For F1 use the first early suffix and adult batch 2 to identify
# gains. T, M and H are separate evoC outcomes. EM measures total.
gain <- eligible$window %in% matches[[plan$screen[1]]]$gain
stopifnot(all(gain==data$panel$gain12[eligible$site]),plan$source[1]=="F1")
first <- eligible$site[gain & depths$F1$both[eligible$site]>=1]
print(head(cbind(data$panel[first,1:3],data$design[first,],
                 paired_response(data,"F1",first,"strand"))))
fit <- rescreen_fit(data,"F1",first)
print(fit$coefficients)

# 4. Every assignment has its own control screen. Where two screening
# controls still span a single batch, verify the corresponding 56a label.
models <- vector("list",nrow(plan))
columns <- list()
for (i in seq_len(nrow(plan))) {
  job <- plan[i,]
  key <- job$source
  control <- na.omit(c(job$adult_first,job$adult_second))
  batch <- unique(data$pools$batch[control])
  gain <- eligible$window %in% matches[[job$screen]]$gain
  if (length(control)==2L && length(batch)==1L) {
    column <- paste0("gain",job$P12,batch)
    failed <- which(gain!=data$panel[[column]][eligible$site])
    if (length(failed)) {
      print(head(eligible[failed,]))
      stop("Unexpected change in the original ",column," screen")
    }
  }
  measurements <- numeric()
  for (depth in minimums) {
    keep <- gain & depths[[key]]$both[eligible$site]>=depth
    use <- eligible$site[keep]
    result <- rescreen_fit(data,key,use)
    models[[i]][[paste0("depth",depth)]] <- result
    measurements[paste0("n",depth)] <- length(use)
    measurements[paste0("coef_",depth,"_",chemical_fields)] <- result$coefficients["A",]
  }
  columns[[i]] <- as.data.frame(t(measurements))
}
saveRDS(models,file.path(out,"rescreen_models.rds"))

# 5. Average repeated screens within each deletion. Each remaining
# adult pair appears in both P12 selections and contributes equally.
stopifnot(identical(windows[1:4],plan[1:4]))
assignments <- bind_cols(windows,bind_rows(columns))
summaries <- assignments %>% select(-source,-discovery,-P12) %>%
  group_by(exclude) %>% summarise(across(everything(),mean),.groups="drop")
print(summaries %>% select(exclude,KR_T,Ac_T,diff_T,diff_C_H,n1,coef_1_T,coef_1_EM))
write_precise(assignments,file.path(out,"rescreen_assignments.tsv"))
write_precise(summaries,file.path(out,"rescreen.tsv"))
cat("Saved",nrow(assignments),"assignments and",nrow(summaries),"omission averages in",out,"\n")
