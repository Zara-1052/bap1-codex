# 85_window_prediction/section_85g_peak_opportunities.R
# Are the developmental windows the same loci that acquire H3K27me3 peaks?
# Unit: a 500 bp window or an eligible H2AK119ub summit in mm10.
# Inputs: 29j02 joint calls and acquired peaks, 29r18 adult gains, 31a
#         full peak bounds, 81d matches and 85b support.
# Outputs: 85_window_prediction/tables/{context_overlap,peak_opportunities,
#          old_peak_opportunities,change_in_opportunities,landmarks}.tsv,
#          overlap_sites.rds and overlap_windows.tsv.gz
# Working directory: research/R
# Rscript 85_window_prediction/section_85g_peak_opportunities.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/window_inputs.R")
summits <- read.delim("29_joint/tables/joint_sites_all.tsv.gz")
acquired <- read.delim("29_joint/tables/acquired_peaks.tsv")
raw <- as.data.frame(readRDS("29_raw/tables/precision/raw_adult_site_map30.rds"))
books <- readRDS("31_panels/tables/paper_peaks.rds")$adult
weight <- assigned_weights() %>% filter(comparison=="raw_U")
input <- study_inputs()
widths <- c(0L,1000L,12500L)
data.table::setDTthreads(1L)

# 1. Retain the earlier and current gain definitions side by side.
# The first count used the old_gains indicator for a secondary summary.
# A new peak additionally requires the separate relative_new criteria.
tested <- raw %>% filter(primary) %>% select(landmark,chrom,center,gain)
q <- summits %>% select(landmark,chrom,center,relative_new,old_gains) %>%
   left_join(tested,by=c("landmark","chrom","center"),relationship="one-to-one")
stopifnot(!anyNA(q),nrow(q)==nrow(tested),setequal(acquired$landmark,q$landmark[q$relative_new]),
          !anyDuplicated(acquired$landmark))
print(with(q,table(earlier=old_gains,principal=gain,new_peak=relative_new)))
print(head(filter(q,old_gains!=gain)))
write_precise(q,file.path(window_tables,"landmarks.tsv"))

# 2. Contrast a full interval with the single summit coordinate.
# The workbook starts and ends are one-based inclusive. Convert only
# the start to obtain zero-based half-open bounds for each up call.
full_gain <- function(d) {
  as.data.frame(d) %>% filter(sign==1L) %>%
    transmute(chrom=Peak_Chr,start=Peak_Start-1L,end=Peak_End) %>% arrange(chrom,start,end,.locale="C")
}
me3 <- full_gain(books$K27me3)
ub <- full_gain(books$K119ub)
print(head(me3))
# At a zero margin a hit requires the one summit base to fall inside
# the 500 bp window. For a full peak, expand the query window instead.
match_landmarks <- function(w,margin) {
  points <- transmute(q,chrom,start=center-margin,end=center+margin+1L)
  extended <- transmute(w,chrom,start=start-margin,end=end+margin)
  hits <- GenomicRanges::findOverlaps(as_bed_ranges(w),as_bed_ranges(points),ignore.strand=TRUE)
  by_window <- S4Vectors::queryHits(hits)
  by_peak <- S4Vectors::subjectHits(hits)
  in_window <- function(flag) tabulate(by_window[flag[by_peak]],nbins=nrow(w))>0L
  near <- tabulate(by_peak,nbins=nrow(q))>0L
  windows <- data.frame(w[c("site","row","chrom","start","end")],
            qualify=tabulate(by_window,nbins=nrow(w))>0L,near_new=in_window(q$relative_new),
            near_increase=in_window(q$gain),earlier=in_window(q$old_gains),
            full_me3_gains=overlaps_bed(extended,me3),full_ub_gains=overlaps_bed(extended,ub))
  stopifnot(all(!windows$near_new | windows$qualify))
  pairs <- data.frame(site=w$site[by_window],landmark=q$landmark[by_peak])
  list(windows=windows,pairs=pairs,near=near)
}

# 3. Frozen windows contributed positive weight in at least one prior
# assignment. The pre-calibration screen uses gain11 and the Ub threshold.
# A summit can be near multiple windows and conversely.
candidates <- filter(input,gain11,Ub_hi)
frozen <- filter(input,row %in% weight$row)
print(table(frozen$arm))
print(table(candidates$arm))
first <- match_landmarks(filter(frozen,arm=="KR"),0L)
print(filter(first$windows,qualify))
print(first$pairs)
results <- links <- summaries <- list()
for (arm in c("KR","Ac","other","overlap")) for (selection in c("pre","frozen")) {
  data <- if (selection=="pre") candidates else frozen
  w <- data[data$arm==arm, ]
  if (!nrow(w)) next
  for (margin in widths) {
    id <- paste(arm,selection,margin)
    result <- match_landmarks(w,margin)
    hit <- result$windows
    results[[id]] <- data.frame(arm,source=selection,margin,hit)
    links[[id]] <- result[c("pairs","near")]
    summaries[[id]] <- data.frame(arm,source=selection,margin,windows=nrow(w),qualify=sum(hit$qualify),
         near_new=sum(hit$near_new),near_increase=sum(hit$near_increase),target_summits=sum(result$near),
         new_summits=sum(result$near & q$relative_new),full_me3_gains=sum(hit$full_me3_gains),
         full_ub_gains=sum(hit$full_ub_gains),earlier=sum(hit$earlier))
  }
}
counts <- bind_rows(summaries)
revised <- select(counts,-earlier)
historical <- counts %>% mutate(near_increase=earlier) %>% select(-earlier)
change <- counts %>% transmute(arm,source,margin,windows,earlier,principal=near_increase,
                                added=near_increase-earlier,near_new,new_summits)
print(change)
new_peaks <- revised %>% filter(arm %in% c("KR","Ac")) %>% rename(type=source) %>%
   transmute(source="new_me3",arm,type,distance=margin,n_windows=windows,
   n_events=nrow(acquired),windows_hit=near_new,events_hit=new_summits)
write_precise(new_peaks,file.path(window_tables,"context_overlap.tsv"))
write_precise(revised,file.path(window_tables,"peak_opportunities.tsv"))
write_precise(historical,file.path(window_tables,"old_peak_opportunities.tsv"))
write_precise(change,file.path(window_tables,"change_in_opportunities.tsv"))
write_precise(bind_rows(results),file.path(window_tables,"overlap_windows.tsv.gz"))
saveRDS(links,file.path(window_tables,"overlap_sites.rds"))
cat(nrow(q),"eligible summits and",nrow(change),"matched and original opportunity rows in",window_tables,"\n")
