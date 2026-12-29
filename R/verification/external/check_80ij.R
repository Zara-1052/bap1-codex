# Rscript verification/external/check_80ij.R
# Require identical values in all recovered tree forecasts before
# checking nonlinear scores, including the full surviving partial run.
source("verification/external/region_checks.R")
source("80_discordance/regional_predictions.R")
inputs <- file.path(Sys.getenv("BAP1_DISCORD_REF"),"tree_recovery/models/folds")
directory <- Sys.getenv("BAP1_REGIONAL_TREES","80_discordance/trees")
results <- list()
for (name in c("all","local")) for (target in regional_targets[1:3]) for (part in 0:4) {
  id <- paste(name,target,part,sep="_")
  x <- readRDS(file.path(directory,paste0(id,".rds")))
  y <- read_parquet(file.path(inputs,paste0(id,".pq")))
  results[[id]] <- compare_tables(x,y,id,c("chrom","start"))
}
save_comparison(do.call(rbind,results),"verification/external/80i_rebuilt.tsv")
check_scores("tree","80j")
stopped <- "../investigations/discordance/logs/trees_partial"
pieces <- list()
for (tag in c("results","blocks")) {
  candidate <- read_tsv(file.path(discord_tables,if (tag=="results") "tree_results.tsv" else "tree_blocks.tsv.gz"))
  candidate <- subset(candidate,cohort=="all" & outcome=="all_CAC_diff")
  file <- paste0("raw_all_all_CAC_diff",if (tag=="blocks") "_blocks" else "",".pq")
  early <- read_parquet(file.path(stopped,file))
  keys <- c("comparison",if (tag=="blocks") "chrom")
  fields <- if (tag=="blocks") c("with_sse","without_sse","sst") else
              c("before","after","delta","genome_lo","genome_hi")
  pieces[[tag]] <- compare_tables(candidate,early,tag,keys,fields,
                 if (tag=="blocks") 2e-9 else 5e-10,1e-11)
}
save_comparison(do.call(rbind,pieces),"verification/external/80ij_interrupted.tsv")
