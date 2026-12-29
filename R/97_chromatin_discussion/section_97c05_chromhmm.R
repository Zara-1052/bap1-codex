# 97_chromatin_discussion/section_97c05_chromhmm.R
# Did H2AK119ub decrease in the bivalent segments shown in Figure 1L?
# Unit    An adult library over either state segments or repeated 10 kb windows centered on those segments.
# Inputs  29ch01 autosomal state intervals, 29ch02 matrix geometry and 29ch11 library integrals.
# Outputs tables/state_support.tsv, state_libraries.tsv, state_dates.tsv and states.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c05_chromhmm.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
folder <- "29_chromhmm/tables"
sums <- read.delim(file.path(folder,"tracks/library_sums.tsv"))
segments <- read.delim(file.path(folder,"state_segments.tsv.gz"))
matrices <- read.delim(file.path(folder,"matrices.tsv"))
annotation <- c(S3="bivalent",S12="active enhancer")

# 1. The displayed values come from the S3 and S12 segments. For
# comparison the heatmap windows extend 5 kb each way from a center
# and may visit the same base several times. Keep both geometries.
support <- segments %>% filter(autosomal,id %in% names(annotation)) %>%
    group_by(id,state) %>%
    summarise(segments=n(),bp=sum(end-start),.groups="drop")
# Both "state12_bivalent" and "state3_bivalent" files refer to S3.
# 29ch01 assigned IDs by coordinates. Collapse only identical geometry.
geometry <- matrices %>% filter(mark=="H2AK119ub",id %in% names(annotation),n==12L) %>%
    group_by(id,rows,upstream,bin_bp) %>%
    summarise(files=n(),matrix_names=paste(matrix,collapse=" | "),.groups="drop")
print(geometry)
support <- left_join(support,geometry,by="id",relationship="one-to-one")
stopifnot(all(support$upstream==5000L))
libraries <- sums %>% filter(mark=="H2AK119ub",id %in% names(annotation)) %>%
  select(id,state,track,genotype,date,readable_total,segments=seg_sum,deeptools_windows=win_sum) %>%
  tidyr::pivot_longer(c(segments,deeptools_windows),names_to="region",values_to="signal") %>%
  mutate(relative_signal=signal/readable_total)
stopifnot(!anyDuplicated(libraries[c("id","region","track")]),
          all(libraries$readable_total>0))

# 2. Compare the six mutants with the six controls, pooling before
# taking the log ratio. For the segment example inspect all twelve
# numerators and denominators side by side.
example <- filter(libraries,id=="S3",region=="segments")
print(example %>% select(track,date,signal,readable_total,relative_signal))
ratio <- function(x,g) log2(mean(x[g=="mut"])/mean(x[g=="ctrl"]))
cat(sprintf("S3 segments, percentile %+.5f, equal total %+.5f log2\n",
    ratio(example$signal,example$genotype),ratio(example$relative_signal,example$genotype)))
summarize_state <- function(rows) {
  rows %>% summarise(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
      percentile=ratio(signal,genotype),equal_total=ratio(relative_signal,genotype),
      .groups="drop")
}
pooled <- libraries %>% group_by(id,state,region) %>% summarize_state()

# 3. Which dates support a decline? Count the signs of the estimates
# within dates. Between-date agreement and the pooled result use
# different weighting of the two larger collections.
dates <- libraries %>% group_by(id,state,region,date) %>% summarize_state()
counts <- dates %>% group_by(id,state,region) %>%
    summarise(dates=n(),negative=sum(equal_total<0),
              minimum=min(equal_total),maximum=max(equal_total),
              date_mean=mean(equal_total),.groups="drop")
states <- inner_join(pooled,counts,by=c("id","state","region"),relationship="one-to-one") %>%
   mutate(percentile_percent=100*(2^percentile-1),
          depth_percent=100*(2^equal_total-1),changes_sign=sign(percentile)!=sign(equal_total))
print(as.data.frame(states))
write_precise(support,file.path(out,"state_support.tsv"))
write_precise(libraries,file.path(out,"state_libraries.tsv"))
write_precise(dates,file.path(out,"state_dates.tsv"))
write_precise(states,file.path(out,"states.tsv"))
cat("Saved",nrow(dates),"date-specific observations and",nrow(states),"pooled estimates in",out,"\n")
