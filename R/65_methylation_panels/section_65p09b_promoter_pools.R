# 65_methylation_panels/section_65p09b_promoter_pools.R
# Are actual promoter changes consistent across pools within each state?
# Unit    A unique 1 kb promoter with both fractions in a matched pair.
# Inputs  65p04 promoter states and run-5 per-pool extracts from 65m01.
# Outputs 65_methylation_panels/tables/ promoter_pool_{states,bed}.tsv,
#         promoter_unmatched.tsv.gz, promoter_pool_missing.tsv, promoter_join.rds.
# From research/R run   Rscript 65_methylation_panels/section_65p09b_promoter_pools.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/state_tables.R")
calls <- read_panel_file("dmr_states.rds")
key <- c("chr","start","end")
report <- c("Active_Promoter","Repressed_Promoter","Unmarked","ALL")

# 1. Match on coordinates after retaining one representative at
# duplicate positions. Every fraction in the historical extract is
# rounded to 0.001. A missing measurement is not a measured zero.
matched <- missed <- list()
for (mark in marks) {
  d <- state_population(calls,"prom",mark)
  x <- regional_extract("promoters",mark)
  positions <- transmute(x$rows,chr=paste0("chr",Chromosome),start=Start,end=End,
                         extract_row=row_number())
  duplicates <- duplicated(positions[key])
  first <- positions[!duplicates,]
  status <- select(d,all_of(key),chromatin_state,state_bed,gene)
  linked <- inner_join(status,first,by=key,relationship="one-to-one")
  omissions <- bind_rows(anti_join(status,first,by=key) %>% mutate(reason="not extracted"),
               anti_join(first,status,by=key) %>% mutate(reason="no DMR test"),
               positions[duplicates,] %>% mutate(reason="duplicate extract"))
  print(table(omissions$reason))
  y <- x$fraction[linked$extract_row,,drop=FALSE]
  stopifnot(all(abs(y*1000-round(y*1000))<1e-9,na.rm=TRUE))
  missed[[mark]] <- omissions
  matched[[mark]] <- list(key=linked,y=y)
}
print(head(matched$mc$key))
write_precise(bind_rows(missed,.id="mark"),file.path(panel_dir,"promoter_unmatched.tsv.gz"))
saveRDS(matched,file.path(panel_dir,"promoter_join.rds"))

# 2. The denominator is the number measured in that pair, not all
# promoters in that state. Compare the historical reference with BED
# left boundaries converted. The underlying fractions stay fixed.
pool_means <- function(mark,pair,definition) {
  d <- matched[[mark]]$key
  y <- matched[[mark]]$y
  c <- y[,paste0("evoC-Bap1-ctrl-",pair)]
  m <- y[,paste0("evoC-Bap1-mut-",pair)]
  use <- is.finite(m) & is.finite(c)
  delta <- 100*(m-c)
  missing <- data.frame(d,ctrl=c,mut=m,mark,pair)[!use,]
  results <- bind_rows(lapply(report,function(label) {
    i <- use & (label=="ALL" | d[[definition]]==label)
    z <- delta[i]
    data.frame(mark,promoter_state=label,pair,n_promoters_measured=sum(i),
       mean_diff_pp=mean(z),median_diff_pp=median(z),pct_positive=100*mean(z>0),pct_zero=100*mean(z==0))
  }))
  list(results=results,missing=missing)
}
female <- pool_means("mc","F","chromatin_state")
print(female$results)
sets <- expand.grid(pair=pair_ids,mark=marks,stringsAsFactors=FALSE)
columns <- c(states="chromatin_state",bed="state_bed")
for (definition in names(columns)) {
  pairs <- lapply(seq_len(nrow(sets)),function(i) {
    pool_means(sets$mark[i],sets$pair[i],columns[[definition]])
  })
  results <- bind_rows(lapply(pairs,function(x) x$results))
  print(results)
  write_precise(results,file.path(panel_dir,paste0("promoter_pool_",definition,".tsv")))
}
missing <- bind_rows(lapply(pairs,function(x) x$missing))
print(missing)
write_precise(missing,file.path(panel_dir,"promoter_pool_missing.tsv"))
cat("Saved matched-pair summaries and",nrow(missing),"missing pair records in",panel_dir,"\n")
