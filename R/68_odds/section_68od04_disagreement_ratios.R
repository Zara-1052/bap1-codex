# 68_odds/section_68od04_disagreement_ratios.R
# Does extending the exact matched sequence remove the difference in discordant calls?
# Unit: a gain versus loss ratio of summed products in one sequence class.
# Inputs: 68od03 numerators, denominators, contributions and chromosome omissions.
# Outputs: tables/odds.tsv and technical_comparisons.tsv.
# Working directory: research/R
# Rscript 68_odds/section_68od04_disagreement_ratios.R

suppressPackageStartupMessages(library(dplyr))
source("68_odds/discordant_products.R")
raw <- data.table::fread(file.path(odds_tables,"odds_omissions.tsv.gz"),data.table=FALSE,
                  colClasses=c(split="character"))
groups <- c("length","group","role","channel")
counts <- c("matched","count_gain","count_loss","shared_words","cross_pairs")
stopifnot(all(raw$ratio>0),!anyDuplicated(raw[c(groups,"sample","split","omit")]))

# 1. Preserve all measured ratios. A null ratio is one. The average
# across mice is taken on the log scale for each screen and omission.
by_class <- split(raw,interaction(raw[groups],drop=TRUE))
summary <- lapply(by_class,function(rows) {
  stopifnot(nrow(rows)==2*4*20)
  mice <- list()
  for (sample in mouse_ids) {
    by_split <- list()
    for (key in age_screens) {
      x <- rows[rows$sample==sample & rows$split==key,]
      by_split[[key]] <- cbind(log_ratio=log(x$ratio[match(0:19,x$omit)]))
    }
    mice[[sample]] <- by_split
  }
  mice$mice <- Map(function(a,b) (a+b)/2,mice$CBM2,mice$CBM3)

  # 2. Calculate support minima on complete chromosomes only. The
  # historical first report lost the omit field during reindexing.
  support <- rows[rows$omit==0,counts]
  stopifnot(nrow(support)==8L)
  sizes <- as.data.frame(as.list(setNames(vapply(support,min,0),paste0(counts,"_min"))))
  bind_rows(lapply(names(mice),function(sample) {
    result <- exp(summarize_screens(mice[[sample]]))
    data.frame(rows[1,groups],sample,result,sizes,row.names=NULL)
  }))
})
results <- bind_rows(summary)
focus <- filter(results,sample=="mice",group=="both",channel %in% c("T_vs_C","H_vs_M"))
print(filter(focus,role=="both_reps"))
write_precise(results,file.path(odds_tables,"odds.tsv"))
write_precise(focus,file.path(odds_tables,"technical_comparisons.tsv"))
cat("Saved",nrow(results),"log-scale comparisons exponentiated to ratios in",odds_tables,"\n")
