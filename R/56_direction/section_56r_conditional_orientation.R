# 56_direction/section_56r_conditional_orientation.R
# Is the direction of discordant draws the same at normal gains and losses within a motif?
# Unit: one written 8-mer on the same chromosome omission in both study groups.
# Inputs: 56q site probabilities and counts for the five assays.
# Outputs: 56_direction/tables/discordant_<assay>{,_estimates,_counts,_oriented}.tsv.gz,
# *_missing.tsv and the eligible model comparisons for each source.
# Working directory: research/R
# Rscript 56_direction/section_56r_conditional_orientation.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/within_word_odds.R")
folder <- file.path(direction_tables,"discordant")
support <- read.delim(file.path(direction_tables,"discordant_support.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
key <- c("series","rule","class_name","screen","omit")

# 1. Inspect the first half of the single-nucleus granule sample.
# Under the one-read rule the two discordant values are counts.
# Under pooled rates those columns are sums of probabilities.
example <- readRDS(file.path(folder,"granule.rds"))[["one_pair 1 both"]]$values
gain <- word_blocks(example[["11 gain"]])$total
loss <- word_blocks(example[["11 loss"]])$total
print(head(cbind(word=0:4095,gain=gain[,"n"],loss=loss[,"n"],high_gain=gain[,"high_only"],
                 low_gain=gain[,"low_only"])[gain[,"n"]>0 & loss[,"n"]>0,]))
print(pool_motifs(gain,loss))

# 2. Compute the ratios first within each sample or across independent
# samples and then after adding the two sets of motif counts.
assay_estimates <- function(stage) {
  cells <- readRDS(file.path(folder,paste0(stage,".rds")))
  rules <- unique(support$rule[support$series==stage])
  records <- list()
  for (rule in rules) for (class_name in channel_rules) for (screen in age_screens) {
    records[[length(records)+1L]] <- compare_words(cells,stage,rule,class_name,screen)
  }
  counts <- bind_rows(lapply(records,"[[","raw"))
  estimates <- bind_rows(lapply(records,"[[","estimates"))
  skipped <- bind_rows(lapply(records,"[[","missing"))
  if (!nrow(skipped)) skipped <- estimates[0,c("series","rule","animal","class_name","screen","omit")]
  # The two cross directions get equal weight on the log scale only
  # if both exist on that exact screen and chromosome deletion.
  cross <- estimates %>% filter(animal %in% c("1vs2","2vs1")) %>%
      group_by(across(all_of(key))) %>% filter(n()==2L) %>%
      summarise(across(all_of(discordant_stats),mean),.groups="drop") %>% mutate(animal="cross")
  summary <- summarize_odds(bind_rows(estimates,cross),discordant_stats)
  # The orientation of individual draws and the conditional comparison
  # between gain and loss words describe different denominators.
  raw <- counts %>% mutate(oriented=100*(favored-other)/n,high_pct=100*favored/n,
     other_pct=100*other/n,mean=50*(favored+other)/n,one_fraction=one/n,
     favorable_discordance=100*high_only/(high_only+low_only),
     orientation_log_odds=if_else(high_only>0 & low_only>0,log2(high_only/low_only),NA_real_),
     favored_coordinate_is_plus=plus/n)
  values <- summarize_odds(raw,discordant_outcomes,TRUE)
  path <- file.path(direction_tables,paste0("discordant_",stage))
  write_precise(counts,paste0(path,"_counts.tsv.gz"))
  write_precise(estimates,paste0(path,"_estimates.tsv.gz"))
  write_precise(skipped,paste0(path,"_missing.tsv"))
  write_precise(summary,paste0(path,".tsv.gz"))
  write_precise(values,paste0(path,"_oriented.tsv.gz"))
  cat(stage,nrow(estimates),"deletions and full fits,",nrow(skipped),"missing\n")
  filter(summary,animal=="cross",metric=="by_exposure",class_name=="both")
}
by_study <- parallel::mclapply(discordant_series,assay_estimates,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_study,is.data.frame,TRUE))
if (length(bad)) stop(by_study[[bad[1]]])
print(bind_rows(by_study))
cat("Saved conditional and direct measurements under",direction_tables,"\n")
