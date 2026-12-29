# 29_visibility/section_29v02c_probe_location.R
# Do five 6 Mb mask totals identify the same interval to a single base?
# Unit: a possible zero-based window start on one of five mm10 autosomes.
# Inputs: the measured lengths and totals from 29v02b, the 27f extra-mask
# runs and the 04a chromosome lengths. No original probe code survives.
# Outputs: historical/probe_locations.tsv and historical/shared_starts.tsv.
# Working directory: research/R
# Rscript 29_visibility/section_29v02c_probe_location.R

library(data.table)
setDTthreads(1L)
source("27_esc/window_features.R")
out <- "29_visibility/historical"
directory <- "27_esc/tables/regions/hidden"
lengths <- fread("04_reference/tables/sequence.tsv")
# Withhold the position in the first reconstruction. Use only the
# reported lengths and counts of extra masked bases as constraints.
targets <- fread(file.path(out,"short_reference_probe.tsv"),select=c("chrom","bp","extra_N"))
stopifnot(!anyDuplicated(targets$chrom),uniqueN(targets$bp)==1L)
targets[,last_start:=lengths$length[match(chrom,lengths$chrom)]-bp]
common_end <- min(targets$last_start)

# 29v02c.1  Search every legal position, including starts between round numbers ----
# A one-base shift adds the base at the right boundary and drops the
# base at the left boundary. The count therefore changes by -1, 0 or
# +1 per step. That increment stays constant until an edge crosses a
# mask boundary. An entire interval of starts can have the same count.
compatible_starts <- function(mask,width,last,target) {
  boundary <- c(mask$start,mask$end)
  points <- c(0L,last,boundary,boundary-width)
  x <- sort(unique(points[points>=0L & points<=last]))
  count <- hidden_bases(mask,x,x+width)
  delta <- diff(count)
  step <- diff(x)
  stopifnot(all(delta==0 | abs(delta)==step))
  low <- head(count,-1L)
  high <- tail(count,-1L)
  # A flat segment contributes every integer start when its level
  # matches. A sloping segment can contribute at most one start.
  flat <- which(delta==0 & low==target)
  cross <- which(delta!=0 & pmin(low,high)<=target & pmax(low,high)>=target)
  hit <- x[cross]+abs(low[cross]-target)
  begin <- c(x[flat],hit)
  end <- c(x[flat+1L],hit)
  # Both endpoints here are candidate *starts*. IRanges uses inclusive
  # one-based endpoints, so add one to both before merging duplicates.
  runs <- IRanges::reduce(IRanges::IRanges(start=begin+1L,end=end+1L))
  data.table(first_start=IRanges::start(runs)-1L,last_start=IRanges::end(runs)-1L,
             n_starts=IRanges::width(runs))
}
inspect <- targets[chrom=="chr2"]
mask <- readRDS(file.path(directory,"chr2.rds"))
possibilities <- compatible_starts(mask,inspect$bp,inspect$last_start,inspect$extra_N)
print(head(possibilities))

# 29v02c.2  Require a common start while retaining the alternatives ----
# The historical log does not say the probes began at the same base.
# Assess that explicit reconstruction and also show how much would
# remain uncertain if one could choose a separate start per chromosome.
per_chromosome <- list()
shared <- NULL
for (i in seq_len(nrow(targets))) {
  row <- targets[i]
  mask <- readRDS(file.path(directory,paste0(row$chrom,".rds")))
  ranges <- compatible_starts(mask,row$bp,row$last_start,row$extra_N)
  per_chromosome[[row$chrom]] <- ranges
  selected <- unlist(Map(seq.int,ranges$first_start,ranges$last_start),use.names=FALSE)
  stopifnot(all(hidden_bases(mask,selected,selected+row$bp)==row$extra_N))
  valid <- selected[selected<=common_end]
  shared <- if (i==1L) valid else intersect(shared,valid)
  cat(row$chrom,length(selected),"compatible within chromosome,",length(shared),
      "still shared after including this chromosome\n")
}
all <- rbindlist(per_chromosome,idcol="chrom")
positions <- data.table(start=shared,end=shared+targets$bp[1],chromosomes=nrow(targets),
                        joint_candidates=common_end+1L)
print(positions)
fwrite(all,file.path(out,"probe_locations.tsv"),sep="\t")
fwrite(positions,file.path(out,"shared_starts.tsv"),sep="\t")
cat("Saved possible positions and the common-start reconstruction in",out,"\n")
