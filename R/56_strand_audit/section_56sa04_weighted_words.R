# 56_strand_audit/section_56sa04_weighted_words.R
# Does apparent strand asymmetry differ between gains and comparable stable windows?
# Unit: a measured site weighted by the two P12 screens, summarized by written 8-mer.
# Inputs: 56sa02 counts, window membership and laboratory state.
# Outputs: aggregates/chr*.rds, tables/{selection,decile_weights,components}.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa04_weighted_words.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/strand_groups.R")
dir.create("56_strand_audit/aggregates",showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. For mouse pair 1 the other adult batch is the second one. A
# gain can appear in one or both screens. Count the difference that
# one-half weighting makes before fitting any genotype contrast.
example <- read_strands("chr1")
first <- screen_weights(example,1)
print(table(first$weight$gain))
print(first$bins)
j <- which(first$weight$gain==.5)[1]
print(data.frame(change=example$change[j,1:2],weight=first$weight$gain[j]))

# 2. The two-strand and strictly one-strand comparisons have
# different subjects on the two axes. Keep a separate total for
# every probability, including the disjoint single-side sets.
collect_groups <- function(chr) {
  d <- read_strands(chr)
  records <- selection <- bins <- components <- list()
  for (pair in 1:2) {
    sets <- screen_weights(d,pair)
    bins[[pair]] <- data.frame(chrom=chr,sets$bins)
    for (group in names(sets$weight)) {
      w <- sets$weight[[group]]
      name <- paste(pair,group,sep="_")
      included <- w>0
      selection[[name]] <- data.frame(pair,chrom=chr,group,sites=sum(d$n[included]),
            windows=sum(included),mass=sum(d$n*w),adult_mean=weighted.mean(d$adult[,pair],d$n*w),
            gc=weighted.mean(d$gc,d$n*w))
      matrix <- summarize_words(d,pair,w)
      stopifnot(abs(sum(matrix[,"grid"])-sum(d$n*w))<1e-6)
      records[[name]] <- matrix
      components[[name]] <- data.frame(pair,group,as.list(colSums(matrix)))
    }
  }
  saveRDS(records,word_totals(chr))
  cat(chr,length(records),"weighted sequence summaries\n")
  list(selection=bind_rows(selection),bins=bind_rows(bins),counts=bind_rows(components))
}
parts <- parallel::mclapply(autosomes,collect_groups,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
windows <- bind_rows(lapply(parts,"[[","selection"))
bins <- bind_rows(lapply(parts,"[[","bins"))
components <- bind_rows(lapply(parts,"[[","counts")) %>% group_by(pair,group) %>%
    summarise(across(everything(),sum),.groups="drop")
print(filter(components,group=="gain") %>% select(pair,grid,cboth,mboth,plus,minus))
write_precise(windows,file.path(strand_tables,"selection.tsv"))
write_precise(bins,file.path(strand_tables,"decile_weights.tsv"))
write_precise(components,file.path(strand_tables,"components.tsv"))
cat("Saved",nrow(windows),"window-selection summaries in",strand_tables,"\n")
