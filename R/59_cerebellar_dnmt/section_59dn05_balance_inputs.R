# 59_cerebellar_dnmt/section_59dn05_balance_inputs.R
# Could different coverage of high-modification or GC-rich sites explain a deletion effect?
# Unit: a measured dyad for level matching and an observed orientation for word matching.
# Inputs: 59dn01 measurements, 4096 scores and common group tags.
# Outputs: 59_cerebellar_dnmt/strata/chr*.rds and tables/stratum_coverage.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn05_balance_inputs.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/balanced_coverage.R")
dir.create(balance_folder,showWarnings=FALSE)
scores <- dnmt_scores()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
# The central CG is present by construction. Count only G and C
# among the six remaining positions of the written reference 8-mer.
gc <- nchar(gsub("[AT]","",scores$word))-2L
stopifnot(min(gc)==0,max(gc)==6,all(gc==gc[scores$comp+1L]))

# 1. In a two-strand dyad the level calculation uses both sides
# once. Exact word matching has one observation per measured strand.
example <- dnmt_panel("chr19")
first <- strand_bins(example,1,strand_percent(example$g),normal_he(example$he),scores,gc)
print(head(data.frame(pos=example$pos[first$level$site],bin=first$level$key,first$level$value)))
print(head(data.frame(pos=example$pos[first$motif$site],side=first$motif$side,
                      word=scores$word[first$motif$key+1L],first$motif$value)))

# 2. Before matching keep each animal and chromosome separate.
# Level strata use a ten-point bin and GC count. For the three
# larger groups also retain a separate row per oriented word.
tabulate_chromosome <- function(chr) {
  d <- dnmt_panel(chr)
  he <- normal_he(d$he)
  p <- strand_percent(d$g)
  sites <- summaries <- rows <- list()
  for (j in 1:4) {
    sample <- dnmt_names[j]
    sets <- strand_bins(d,j,p,he,scores,gc)
    for (kind in names(sets)) {
      obs <- sets[[kind]]
      label <- paste(sample,kind)
      sites[[label]] <- obs[setdiff(names(obs),"value")]
      groups <- if (kind=="motif") motif_groups else dnmt_groups[-1]
      width <- if (kind=="motif") 4096L else 70L
      for (group in groups) for (screen in age_screens) {
        use <- dnmt_member(d$tags,group,screen)[obs$site]
        counts <- stratum_totals(obs,use,width)
        id <- paste(kind,group,screen,j)
        summaries[[id]] <- counts
        rows[[id]] <- data.frame(chrom=chr,sample,kind,group,screen,observations=sum(use),
                                 occupied=sum(counts[,"n"]>0))
      }
    }
  }
  saveRDS(list(sites=sites,summaries=summaries),file.path(balance_folder,paste0(chr,".rds")))
  cat(chr,length(summaries),"count and response tables\n")
  bind_rows(rows)
}
by_chromosome <- parallel::mclapply(autosomes,tabulate_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chromosome,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chromosome[[bad[1]]])
coverage <- bind_rows(by_chromosome)
print(coverage %>% filter(group=="gain",screen=="11") %>% group_by(kind,sample) %>%
            summarize(total=sum(observations),.groups="drop"))
write_precise(coverage,file.path(dnmt_tables,"stratum_coverage.tsv"))
cat(nrow(coverage),"stratum definitions saved in",balance_folder,"\n")
