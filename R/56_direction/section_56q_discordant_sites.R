# 56_direction/section_56q_discordant_sites.R
# Does orientation differ between normal gains and losses within the same 8-mer?
# Unit: two read marginals at a CpG, sometimes two observations in the same nucleus.
# Inputs: 56h external counts, 56e pooled reference classes and 56o nuclear pairs.
# Outputs: 56_direction/tables/discordant/<series>.rds and discordant_support.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56q_discordant_sites.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/discordant_draws.R")
panel <- paired_panel()
rules <- sequence_groups(panel)[channel_rules]
folder <- file.path(direction_tables,"discordant")
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. The single-read case makes the distinction between the two
# orientations directly observable. There is one draw on each side.
# Retain ties and keep multiple nuclei at the same site separate.
nuclei <- discordant_inputs("granule",panel)
one <- nuclei$one_pair[[1]]
print(head(one))
print(table(one$plus_m,one$minus_m))
example <- discordant_cells(one,panel,rules$both,TRUE)
print(head(example$values[["11 gain"]]))
cat(length(unique(one$site)),"distinct sites in",nrow(one),"nucleus-by-site pairs\n")

# 2. For greater depth use the observed proportion on each side.
# Product terms are probabilities for independent draws. Coverage and
# reference rules remain distinct across WGBS, TAB, cortex and nanopore.
process_assay <- function(series) {
  samples <- if (series=="granule") nuclei else discordant_inputs(series,panel)
  support <- estimates <- list()
  for (rule in names(samples)) for (j in 1:2) {
    d <- samples[[rule]][[j]]
    for (class_name in names(rules)) {
      result <- discordant_cells(d,panel,rules[[class_name]],rule=="one_pair")
      key <- paste(rule,j,class_name)
      estimates[[key]] <- result
      support[[key]] <- data.frame(series,rule,animal=j,class_name,eligible=nrow(d),
               selected=length(result$site),distinct_sites=n_distinct(result$site),
               words=n_distinct(result$word),reverse=sum(result$flip))
    }
    cat(series,rule,j,nrow(d),"eligible measurements\n")
  }
  saveRDS(estimates,file.path(folder,paste0(series,".rds")))
  bind_rows(support)
}
by_series <- parallel::mclapply(discordant_series,process_assay,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_series,is.data.frame,TRUE))
if (length(bad)) stop(discordant_series[bad[1]]," ",by_series[[bad[1]]])
sizes <- bind_rows(by_series)
print(filter(sizes,class_name=="both"))
write_precise(sizes,file.path(direction_tables,"discordant_support.tsv"))
cat(nrow(sizes),"profile sizes saved, with per-chromosome strata under",folder,"\n")
