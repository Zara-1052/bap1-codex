# 29_coding/section_29c18_block_responses.R
# Do positions with stronger H3K36me2 or H3K27me1 responses also differ in the other marks?
# Unit    A weighted within-gene contrast in one sample, then one assay and one age interaction.
# Inputs  29c15 block measurements and 29c16–17 weight sets.
# Outputs 29_coding/tables/ me1_within_initial and within_orientation_initial effects, samples, designs and chromosome draws.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c18_block_responses.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_tests.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
panels <- list(map30=load_blocks("map30"),unique=load_blocks("unique"))
input <- c(me1_within="me1",within_orientation="orientation")
d <- panels$map30$blocks
draws <- chromosome_draws(d$chrom)
stopifnot(identical(d$block,panels$unique$blocks$block))
saveRDS(draws,file.path(within_out,paste0("block_chromosomes_",study_stage,".rds")))

# 29c18.1  Inspect a single selection and the independent measurements ----
# Each row is an assay library. High and low refer to positions
# selected by H3K36me2. The H3K27me3 measurement is independent.
weights <- readRDS(file.path(within_out,paste0("orientation_assignments_",study_stage,".rds")))
first <- which(vapply(weights,function(x) {
  s <- x$tag
  s$mode=="map30" && s$area=="internal" && s$driver=="k36" && s$match=="sequence"
},TRUE))
stopifnot(length(first)==1L)
example <- measure_pair(panels$map30,weights[[first]],draws)
print(example$samples[readout=="adult" & measure=="ratio",.(key,condition,high_signal,low_signal,log_contrast)])
print(example$design[["ratio adult"]])
print(example$effects[measure=="ratio",.(readout,estimate,low,high,chr_low,chr_high)])

# 29c18.2  Repeat for all prespecified arms and scales ----
# The ratio of weighted means emphasizes high-signal positions.
# The mean of log differences uses the mark-specific pseudocount
# before weighting. Keep both, plus uncertainty across samples and
# across whole chromosomes. They answer different questions.
for (series in names(input)) {
  weights <- readRDS(file.path(within_out,paste0(input[[series]],"_assignments_",study_stage,".rds")))
  estimates <- parallel::mclapply(weights,function(x) measure_pair(panels[[x$tag$mode]],x,draws),
                                  mc.cores=workers)
  bad <- which(!vapply(estimates,is.list,TRUE))
  if (length(bad)) stop("Check ",series," selection ",bad[1]," ",estimates[[bad[1]]])
  table <- rbindlist(lapply(estimates,"[[","effects"),fill=TRUE)
  samples <- rbindlist(lapply(estimates,"[[","samples"))
  if (series=="within_orientation") stopifnot(all(table$driver!=table$readout))
  write_precise(table,stage_name(series,"effects"))
  write_precise(samples,stage_name(series,"samples",TRUE))
  saveRDS(lapply(estimates,"[[","design"),file.path(within_out,paste0(series,"_",study_stage,"_designs.rds")))
  cat(series,nrow(table),"effects and",nrow(samples),"library contrasts in",within_out,"\n")
}
