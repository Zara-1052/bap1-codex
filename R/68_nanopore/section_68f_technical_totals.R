# 68_nanopore/section_68f_technical_totals.R
# Can the published number of calls and strand depth be reconstructed from the BED rows?
# Unit: one technical library at a specified minimum number of valid calls.
# Inputs: 68d chromosome summaries and depth histograms, 68e supplemental tables.
# Outputs: 68_nanopore/tables/{public_totals,public_totals_initial}.tsv
# Working directory: research/R
# Rscript 68_nanopore/section_68f_technical_totals.R

source("68_nanopore/nano_inputs.R")
supplement <- readRDS(file.path(nano_tables,"supplement_tables.rds"))
samples <- read.delim(file.path(nano_tables,"samples.tsv"))
depths <- c(1,5)
data.table::setDTthreads(1)
totals <- list()

# 1. In S1 the fifth column is the strand-level depth. In S2 the
# first four rows after the two headers describe the same technical
# libraries. An empty mouse cell continues the preceding mouse.
s1 <- do.call(rbind,supplement$S1[2:5])
s2 <- do.call(rbind,supplement$S2[3:6])
print(s1)
print(s2)
stopifnot(all(s1[,3]==s2[,3]),all(s1[c(1,3),2]==paste0("CBM",samples$mouse[c(1,3)])))

# 2. Obtain the median from the depth histogram. Count each strand
# once even though it appeared on two lines. The denominator for each
# modification is H + M + C over all qualifying reads in the library.
for (i in seq_len(nrow(samples))) {
  sample <- samples$sample[i]
  df <- read.delim(file.path(nano_tables,paste0(sample,"_bed.tsv")))
  histogram <- read.delim(file.path(nano_tables,paste0(sample,"_depth.tsv")))
  stopifnot(sum(histogram$n*histogram$depth)==sum(df$valid),
     all(df$n_strands==df$visible+df$mask_C+df$mask_G+df$mask_both))
  for (minimum in depths) {
    d <- histogram[histogram$depth>=minimum, ]
    n <- sum(d$n)
    indices <- c((n-1)%/%2,n%/%2)
    median <- mean(d$depth[findInterval(indices,cumsum(d$n))+1L])
    suffix <- if (minimum==1) "" else "_d5"
    counts <- colSums(df[paste0(nano_fields,suffix)])
    names(counts) <- nano_fields
    calls <- sum(df[[paste0("valid",suffix)]])
    stopifnot(calls==sum(counts[1:3]),calls==sum(d$n*d$depth))
    totals[[length(totals)+1L]] <- data.frame(sample,minimum,bed_lines_all_depths=2*sum(df$n_strands),
        covered_strands=n,pairs_all_depths=sum(df$pairs),masked_all_depths=sum(df$n_strands-df$visible),
        calls,as.list(counts),median,pct_M=unname(100*counts["M"]/calls),pct_H=unname(100*counts["H"]/calls),
        reported_median=as.integer(s1[i,ncol(s1)]),reported_calls=as.numeric(gsub(",","",s2[i,ncol(s2)-2L])),
        reported_M=as.numeric(s2[i,ncol(s2)-1L]),reported_H=as.numeric(s2[i,ncol(s2)]))
  }
}
summary <- dplyr::bind_rows(totals)
print(summary)
# Earlier headings hid which counts always used all depths. This
# clarification changes the three headings alone. Keep both versions.
initial <- summary
names(initial) <- sub("_all_depths$","",names(initial))
write_precise(initial,file.path(nano_tables,"public_totals_initial.tsv"))
write_precise(summary,file.path(nano_tables,"public_totals.tsv"))
cat("Saved totals with and without the minimum-five rule in",nano_tables,"\n")
