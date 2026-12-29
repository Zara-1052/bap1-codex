# 39_contact_reviews/section_39m2_spatial_draws.R
# How many placements of the measured widths also reach a nominated loop?
# Unit  one placement of the full query set inside the pooled control footprint
# Inputs  39m1 masked queries, genomic segments and two loop target versions
# Outputs  39_contact_reviews/tables/spatial_draws/*.rds and spatial_streams.tsv
# Working directory  research/R. Rscript 39_contact_reviews/section_39m2_spatial_draws.R

source("31_panels/panel_intervals.R")
source("39_contact_reviews/footprint_locations.R")
out <- "39_contact_reviews/tables"
folder <- file.path(out,"spatial_draws")
data <- readRDS(file.path(out,"spatial_inputs.rds"))
space <- data$footprint
targets <- lapply(data$targets,target_sequences)
lengths <- space$end - space$start
cumulative <- c(0,cumsum(as.numeric(lengths)))
offset <- genome_offset(space$chrom)
# Build a one-based lookup once. It is shared, read-only, across workers.
positions <- rep.int(seq_len(nrow(space)), lengths)
stopifnot(all(positions[head(cumulative,-1L) + 1L] == seq_len(nrow(space))),
          all(positions[tail(cumulative,-1L)] == seq_len(nrow(space))))
draws <- 10000L
streams <- 24L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
requested <- strsplit(Sys.getenv("HIC_SPATIAL_QUERIES",""),",",fixed = TRUE)[[1L]]
if (!length(requested)) requested <- names(data$queries)
stopifnot(all(requested %in% names(data$queries)))

# 39m2.1  Preserve the archived random streams, separately from CPU use ----
# The original reset seed 42 for every query set. A stream represents
# one of the 24 work chunks; the number of active workers can be smaller.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(42L)
seeds <- sample.int(.Machine$integer.max, streams)
counts <- draws %/% streams + as.integer(seq_len(streams) <= draws %% streams)
assignment <- data.table(stream = seq_len(streams), draws = counts, seed = seeds)
fwrite(assignment,file.path(out,"spatial_streams.tsv"),sep = "\t")
print(head(assignment))

# 39m2.2  Check the first draw in each stream against direct overlaps -----
# Draw the locations once per iteration for every target, then compare
# both versions of the loop coordinates on exactly those locations.
one_stream <- function(i, width) {
    set.seed(seeds[i])
    totals <- matrix(0L,counts[i],length(targets),dimnames = list(NULL,names(targets)))
    for (j in seq_len(counts[i])) {
        draw <- place_query(width,space,cumulative,positions)
        totals[j, ] <- placement_counts(draw,width,offset,targets)
        if (j == 1L) {
            stopifnot(all(draw$start >= space$start[draw$segment]),
                   all(draw$start + width <= space$end[draw$segment]))
            reference <- data.table(chrom = space$chrom[draw$segment],start = draw$start,end = draw$start + width)
            direct <- vapply(data$targets, function(x) sum(hits(reference,x)), 1L)
            stopifnot(all(direct == totals[j, ]))
            first <- reference
        }
    }
    list(count = totals, first = first)
}
for (name in requested) {
    query <- data$queries[[name]]
    width <- query$end - query$start
    stopifnot(max(width) <= max(lengths))
    # Every worker receives an explicit saved seed. Disable additional
    # fork-based seeding to keep results independent of process scheduling.
    result <- parallel::mclapply(seq_len(streams),one_stream,width = width,mc.cores = workers,mc.set.seed = FALSE)
    bad <- which(!vapply(result,is.list,TRUE))
    if (length(bad)) stop("Failed stream ",bad[1L]," for ",name,": ",result[[bad[1L]]])
    observed <- vapply(data$targets,function(x) sum(hits(query,x)),1L)
    total <- do.call(rbind,lapply(result,"[[","count"))
    stopifnot(nrow(total) == draws)
    file <- file.path(folder,paste0(name,".rds"))
    saveRDS(list(query = query, observed = observed, draws = total,
                 examples = lapply(result,"[[","first"), seeds = seeds),file)
    cat("Saved", name, "with", nrow(total), "placements in", file,"\n")
    print(rbind(observed = observed, null = colMeans(total)))
}
