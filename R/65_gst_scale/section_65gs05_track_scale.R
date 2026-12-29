# 65_gst_scale/section_65gs05_track_scale.R
# What multiplier separates a library's RPKM and percentile-normalized tracks?
# Unit    The 50 bp bin, weighted once per bin for the inferred factor.
# Inputs  65gs01 signal dictionaries, 65gs04 readable masks and 65ga01 track labels.
# Outputs 65_gst_scale/tables/ percentile_factors.tsv, ratio_histograms.rds,
#         track_totals.tsv and track_offsets.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs05_track_scale.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_scale/histograms.R")
lib <- gst_libraries()
threshold_height <- 1

# 1. Percentile heights were rounded in the laboratory. Estimate
# the original divisor where the reported value is at least one.
# A frequent height pair receives the number of bins where it
# occurs, including on X. Read each chromosome only once per pair.
one_track <- function(i) {
  pooled <- i>nrow(lib)
  if (pooled) {
    genome <- i-nrow(lib)
    name <- c("pooled_MeCP2Ctrl","pooled_MeCP2Mut")[genome]
    stage <- "adult"
    batch <- "pooled"
    genotype <- c("ctrl","mut")[genome]
    kinds <- "pooled"
  } else {
    name <- lib$track[i]
    stage <- lib$stage[i]
    batch <- lib$batch[i]
    genotype <- lib$genotype[i]
    kinds <- c("norm","rnorm")
  }
  summary <- frequency <- list()
  for (chr in chromosomes) {
    readable <- read_scale(file.path("masks",paste0(chr,".rds")))$readable
    for (kind in kinds) {
      y <- if (pooled) track_values(name,chr) else track_values(name,chr,kind)
      stopifnot(length(y)==length(readable))
      if(kind=="norm") original <- y
      if(kind=="rnorm") {
        use <- y>=threshold_height
        frequency[[chr]] <- frequencies(original[use]/y[use])
      }
      # Compare a sum over readable 50 bp bins with a full-autosome
      # integral where the last partial bin has its actual width.
      whole <- if (chr=="chrX") 0 else {
        last <- valid_bins[chr]
        sum(y[seq_len(last)])*width_bp-(last*width_bp-bp[chr])*y[last]
      }
      summary[[paste(chr,kind)]] <- data.frame(track=name,stage,batch,genotype,kind,chrom=chr,
          readable_total=sum(y[readable])*width_bp,whole_total=whole,row.names=NULL)
    }
  }
  details <- bind_rows(summary)
  factors <- histogram <- NULL
  if (!pooled) {
    histogram <- bind_rows(frequency) %>% group_by(value) %>% summarise(n=sum(n),.groups="drop")
    q <- height_quantile(histogram$value,histogram$n,c(.01,.5,.99))
    factors <- data.frame(track=name,stage,batch,genotype,nf_obs=q[2],nf_q01=q[1],nf_q99=q[3],
                         n_bins=sum(histogram$n))
    cat(name,factors$n_bins,"bins, observed divisor",q[2],"\n")
  }
  list(factors=factors,frequencies=histogram,details=details)
}
example <- one_track(1L)
print(example$factors)
print(head(example$details))

# 2. Read the two pooled adult tracks independently of individual
# libraries. No normalization divisor can be computed from a single
# pooled file. Preserve the 30 observed factor distributions.
rest <- parallel::mclapply(2:(nrow(lib)+2L),one_track,mc.cores=workers)
measurements <- c(list(example),rest)
stopifnot(all(vapply(measurements,is.list,TRUE)))
factors <- bind_rows(lapply(measurements,"[[","factors"))
histograms <- lapply(measurements[seq_len(nrow(lib))],"[[","frequencies")
names(histograms) <- lib$track
details <- bind_rows(lapply(measurements,"[[","details"))
stopifnot(identical(factors$track,lib$track),nrow(details)==62L*length(chromosomes))
saveRDS(histograms,file.path(scale_tables,"ratio_histograms.rds"))
write_precise(factors,file.path(scale_tables,"percentile_factors.tsv"))
write_precise(details,file.path(scale_tables,"chromosome_totals.tsv"))

# 3. Compare arithmetic group means, taking the log only after
# pooling. In later sections the contrast of mean log2 factors
# has a distinct interpretation.
totals <- details %>% group_by(track,stage,batch,genotype,kind) %>%
    summarise(readable_total=sum(readable_total),whole_total=sum(whole_total),.groups="drop")
offsets <- totals %>% group_by(stage,batch,kind) %>%
    summarise(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
               log2_mut_over_ctrl=log2_group_ratio(readable_total,genotype),
               whole_log2_mut_over_ctrl=log2_group_ratio(whole_total,genotype),.groups="drop")
print(offsets,width=Inf)
write_precise(totals,file.path(scale_tables,"track_totals.tsv"))
write_precise(offsets,file.path(scale_tables,"track_offsets.tsv"))
cat("Saved observed factors, chromosome totals and genotype ratios in",scale_tables,"\n")
