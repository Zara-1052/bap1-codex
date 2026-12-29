# 65_histones/03_adult/section_65n6_tied_regions.R
# Why can the high-signal region in a six-column SEACR peak lack its right endpoint?
# Unit    One merged H2AK119ub peak in three developmental controls
# Inputs  The three integer bedGraphs corresponding to 65n5, with the same 0.01 threshold
# Outputs 65_histones/03_adult/tables/developmental/{merge_runs.tsv,high_regions.tsv.gz}
# From research/R on EC2 in mariner_env run
# Rscript 65_histones/03_adult/section_65n6_tied_regions.R

suppressPackageStartupMessages(library(data.table))
source("91_alignment/seacr.R")
setDTthreads(1L)
out <- "65_histones/03_adult/tables/developmental"
directory <- file.path(Sys.getenv("LAB_1","/data/rs_256"),"workdir/seacr.aug12.all.frag")
libraries <- c("sorted_H2AK119ub_ctrl_1_early","sorted_H2AK119ub_ctrl_1_late","sorted_H2AK119ub_ctrl_4_late")
tail_fraction <- 0.01

# 1. SEACR 1.1 sums area across adjacent coverage runs. A tie within
# a contiguous block spans from the first maximum to the end of the last.
# Preserve the first-row skip and terminal omissions for this diagnostic.
# See 91l1 for the separate correction to boundary handling.
high_blocks <- function(name) {
  path <- file.path(directory,paste0(name,"_aligned_reads_treat_integer.bdg"))
  graph <- fread(path,header = FALSE,col.names = c("chrom","start","end","height"))
  stopifnot(all(graph$start < graph$end),all(graph$height > 0))
  runs <- nrow(graph)
  graph <- graph[-1L]
  graph[, block := cumsum(chrom != shift(chrom,fill = "") | start != shift(end,fill = -1L))]
  graph[, area := as.numeric(end-start)*height]
  groups <- graph[,.(chrom = first(chrom),start = first(start),end = last(end),
                     auc = sum(area),peak = max(height)),by = block]
  groups <- groups[-.N]
  threshold <- area_cutoff(groups$auc,tail_fraction)
  passing <- groups[auc > threshold]
  keep <- graph$block %in% passing$block
  candidate <- graph[keep,.(block,start,end,height)]
  candidate[, maximum := passing$peak[match(block,passing$block)]]
  bounds <- candidate[height == maximum,.(rs = first(start),re = last(end)),by = block]
  stopifnot(identical(bounds$block,passing$block))
  passing[, c("rs","re") := bounds[,.(rs,re)]]
  counts <- data.frame(library = name,runs,blocks = nrow(groups),threshold,passing = nrow(passing))
  list(passing = passing,counts = counts)
}

# 2. Merge neighboring selected blocks. The original awk expression
# closed the assignment before appending the second block's end. For
# equal maximal heights across blocks this left only "chrom:start-".
# The repaired label appends that end. Intervening bases need not share
# the maximum. The first five columns are unchanged.
merge_high <- function(data) {
  x <- data$passing
  distance <- as.numeric(sprintf("%.6g",mean(x$end-x$start)/10))
  x[, group := cumsum(chrom != shift(chrom,fill = "") | start >= shift(end,fill = -1L)+distance)]
  results <- x[,.(chrom = first(chrom),start = first(start),end = last(end),
                  auc = sum(auc),height = max(peak),blocks = .N),by = group]
  x[, maximum := results$height[group]]
  tips <- x[peak == maximum,.(rs = first(rs),re = last(re),ties = .N),by = group]
  stopifnot(identical(results$group,tips$group))
  results[, c("rs","re","ties") := tips[,.(rs,re,ties)]]
  results <- results[-.N]
  results[, original := paste0(chrom,":",rs,"-",ifelse(ties > 1L,"",as.character(re)))]
  results[, fixed := paste0(chrom,":",rs,"-",re)]
  results[, library := data$counts$library]
  results[, last_single_base := rs+1L]
  counts <- data.frame(data$counts,gap = distance,merged = nrow(results),
                       missing_end = sum(results$ties > 1L))
  stopifnot(all(results$rs >= results$start),all(results$re <= results$end),all(results$re > results$rs))
  print(counts)
  list(rows = results,counts = counts,blocks = x)
}

# 3. Follow one tied interval. Only the developmental samples here
# have their own integer bedGraphs. No endpoint from these controls
# is assigned to an adult experimental library.
example <- merge_high(high_blocks(libraries[1]))
tie <- example$rows[ties > 1L][1]
print(tie)
print(example$blocks[group == tie$group])
remaining <- lapply(libraries[-1],function(id) merge_high(high_blocks(id)))
all_sets <- c(list(example),remaining)
rows <- rbindlist(lapply(all_sets,"[[","rows"))
counts <- rbindlist(lapply(all_sets,"[[","counts"))
fwrite(rows,file.path(out,"high_regions.tsv.gz"),sep = "\t")
fwrite(counts,file.path(out,"merge_runs.tsv"),sep = "\t")
cat("Saved",sum(counts$missing_end),"restored labels among",nrow(rows),"developmental peaks to",out,"\n")
