# 65_histones/05_placement/history/section_65w2_prefix_draws.R
# Historical error only. Which null counts come from treating every
# allowed interval end as an additional chromosome length?
# Unit    One reassignment of all query widths, scored against every
#         target by counting overlapping pairs, including multiplicity.
# Inputs  65w staged and masked BED sets, 31i3 historical sampler.
# Outputs 65_histones/05_placement/history/draws/<study>_<mode>_<query>.rds.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/history/section_65w2_prefix_draws.R

source("31_panels/historical/prefix_sampler.R")
folder <- "65_histones/05_placement"
out <- file.path(folder,"history","draws")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
autosomes <- paste0("chr",1:19)
seed <- 42L
draws <- 10000L
streams <- 30L
# Set HISTONE_QUERIES to comma-separated study_mode_query keys to
# rerun particular queries. The default recomputes every set from seed.
selected <- Sys.getenv("HISTONE_QUERIES","")
keys <- strsplit(selected,",",fixed=TRUE)[[1]]

# 1. A query may overlap more than one target interval. Independently
# index the starts and ends for all target sets. An overlap with [s,e)
# contributes once for every target starting before e and ending after s.
# Use the same 200 Mb chromosome offsets as the historical 31i3 stream.
endpoint_index <- function(targets,edge) {
  coordinates <- lapply(targets,function(d) {
    offset <- (match(d$chrom,autosomes)-1L)*2e8
    offset+d[[edge]]
  })
  positions <- sort(unique(unlist(coordinates,use.names=FALSE)),method="radix")
  cumulative <- vapply(coordinates,function(v) {
    # Entry i+1 gives the number of endpoints through position i.
    c(0L,cumsum(tabulate(match(v,positions),nbins=length(positions))))
  },integer(length(positions)+1L))
  list(positions=positions,cumulative=cumulative)
}
pair_totals <- function(left,right,begins,ends) {
  a <- 1L+findInterval(right,begins$positions,left.open=TRUE)
  b <- 1L+findInterval(left,ends$positions)
  colSums(begins$cumulative[a,,drop=FALSE])-colSums(ends$cumulative[b,,drop=FALSE])
}

# 2. Reproduce the 30 random streams in the logged order without
# requiring 30 processors. The shared draw is reused across targets.
# Pair-count nulls here differ from the one-hit test in 31i3.
simulate <- function(query,space,begins,ends) {
  index <- prefix_index(space)
  widths <- query$end-query$start
  lengths <- draws%/%streams+as.integer(seq_len(streams)<=draws%%streams)
  set.seed(seed)
  seeds <- sample.int(.Machine$integer.max,streams)
  n_targets <- ncol(begins$cumulative)
  counts <- matrix(0L,draws,n_targets,dimnames=list(NULL,colnames(begins$cumulative)))
  row <- 0L
  for (j in seq_len(streams)) {
    set.seed(seeds[j])
    for (i in seq_len(lengths[j])) {
      left <- draw_prefix(index,widths)
      row <- row+1L
      counts[row,] <- as.integer(pair_totals(left,left+widths,begins,ends))
    }
  }
  stopifnot(row==draws)
  list(counts=counts,seed=seeds,block=lengths,widths=widths)
}

# 3. Recover the archived count statistic before interpreting any
# change in the legal placement calculation. This deliberately carries
# the earlier coordinate convention and the historical sampling error.
for (study in c("S1G_candidate","H2AZ")) {
  inputs <- readRDS(file.path(folder,"tables",paste0(study,".rds")))$masked
  for (mode in intersect(c("fullpeak","summit"),names(inputs))) {
    groups <- inputs[[mode]]
    jobs <- paste(study,mode,names(groups),sep="_")
    use <- if (nzchar(selected)) which(jobs %in% keys) else seq_along(jobs)
    if (!length(use)) next
    starts <- endpoint_index(groups,"start")
    ends <- endpoint_index(groups,"end")
    for (i in use) {
      query <- groups[[i]]
      offset <- (match(query$chrom,autosomes)-1L)*2e8
      obs <- pair_totals(query$start+offset,query$end+offset,starts,ends)
      name <- names(groups)[i]
      space <- inputs$universe[[sub("_(up|dn)$","",name)]]
      cat(format(Sys.time()),jobs[i],"widths",nrow(query),"pairs",obs,"\n")
      fit <- simulate(query,space,starts,ends)
      fit$observed <- obs
      path <- file.path(out,paste0(jobs[i],".rds"))
      saveRDS(fit,path)
      cat("Saved",path,"mean pair counts",round(colMeans(fit$counts),3),"\n")
    }
  }
}
