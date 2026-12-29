# 80_discordance/section_80j_tree_scores.R
# Does a nonlinear forecast retain its advantage across chromosomes?
# Unit: one chromosome's squared error, from the five held groups.
# Inputs: 80g predictors and memberships, 80i held predictions and 80h scores.
# Outputs: 80_discordance/tables/tree_results.tsv, tree_blocks.tsv.gz,
# tree_vs_ridge.tsv
# Working directory: research/R
# Rscript 80_discordance/section_80j_tree_scores.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/regional_predictions.R")
source("shared/precision.R")
directory <- Sys.getenv("BAP1_REGIONAL_TREES","80_discordance/trees")
input <- model_input()
outcomes <- regional_targets[1:3]
cohorts <- c("all","local")
key <- c("chrom","start")
data.table::setDTthreads(1L)

# 1. Assemble each set of test forecasts by genomic coordinates.
# Check the chromosome, direction and actual response before scoring.
held_predictions <- function(cohort,target) {
  set <- prediction_sets("raw",cohort,target)
  z <- region_cohort(input,cohort,set$fields,target)
  read_part <- function(k) {
    file <- file.path(directory,paste0(cohort,"_",target,"_",k,".rds"))
    held <- readRDS(file)
    i <- (z$chr_n-1L)%%5L==k
    stopifnot(nrow(held)==sum(i),all(z$chrom[i]==held$chrom),all(z$start[i]==held$start),
              all(z[[target]][i]==held[[target]]))
    held
  }
  forecasts <- bind_rows(lapply(0:4,read_part))
  stopifnot(!anyDuplicated(forecasts[key]),nrow(forecasts)==nrow(z))
  prediction <- left_join(z[key],forecasts,by=key,relationship="one-to-one")
  list(data=z[c("chrom","start","chr_n")],observed=prediction[[target]],
          predictions=as.list(prediction[names(set$models)]),pairs=set$pairs)
}
example <- held_predictions("all","adult_T")
print(head(data.frame(example$data,total=example$observed,full=example$predictions$all,
                   reduced=example$predictions$no_histone_U)))

# 2. Each held bin contributes once to each comparison of nested
# models. A chromosome counts as a win only when its total squared
# error decreases, before rounding either prediction.
scores <- blocks <- list()
for (cohort in cohorts) for (target in outcomes) {
  x <- held_predictions(cohort,target)
  result <- compare_forecasts(x$data,x$observed,x$predictions,x$pairs)
  id <- paste(cohort,target)
  scores[[id]] <- data.frame(outcome=target,result$results,mode="raw",cohort,method="tree")
  blocks[[id]] <- data.frame(outcome=target,result$blocks,mode="raw",cohort,method="tree")
}
tree <- bind_rows(scores)
losses <- bind_rows(blocks)
print(filter(tree,comparison=="added_histone_U"))
write_precise(tree,file.path(discord_tables,"tree_results.tsv"))
write_precise(losses,file.path(discord_tables,"tree_blocks.tsv.gz"))

# 3. Compare the added information under both fitting choices.
# The linear prediction held out one chromosome at a time. Trees
# held out groups of three or four, so the training sets also differ.
linear <- read.delim(file.path(discord_tables,"linear_results.tsv"))
comparison <- left_join(tree,linear,by=c("mode","cohort","outcome","comparison","n"),
                  suffix=c("_tree","_ridge"),relationship="one-to-one")
stopifnot(!anyNA(comparison$delta_ridge))
write_precise(comparison,file.path(discord_tables,"tree_vs_ridge.tsv"))
cat(nrow(comparison),"comparisons in",discord_tables,"\n")
