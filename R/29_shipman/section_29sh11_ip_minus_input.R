# 29_shipman/section_29sh11_ip_minus_input.R
# Is the residual H3K36me3 IP contrast larger than the contrast in input DNA?
# Unit    an independent library ratio, then IP minus input log2 contrast under a specified assignment
# Inputs  29sh03 deposited signals, 29sh04 fixed weights and 29sh10 masked-reference midpoint counts
# Outputs IP and input library ratios, nonzero support, both uncertainty intervals and chromosome omissions
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh11_ip_minus_input.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")

# 29sh11.1  Follow one comparison on the same 1,684 and 521 bins ----
# Compare high and low H3K27me3 bins in each of three input and
# three IP libraries from the same cell-line condition. The mass per
# group sums to one. Keep zero counts in covered windows.
first <- readRDS(file.path(out,"matches/intergenic_QuiKO_H3K27me3_1.rds"))
rows <- first$row0+1L
chrom <- profiles$grid$chrom[rows]
weights <- first$weights$adjusted
input <- sampled_counts(counts,rows,"input","mq3")
ip <- sampled_counts(counts,rows,"H3K36me3","mq3")
input_ratio <- profile_ratios(chrom,weights,input)
ip_ratio <- profile_ratios(chrom,weights,ip)
print(input_ratio$log2_ratio)
print(ip_ratio$log2_ratio)
print(mean_difference(input_ratio,ip_ratio))

# 29sh11.2  Measure every library separately ----
# MAPQ 3, MAPQ 30 and the stricter endpoint collapse refer to the
# same random template sample. The deposited CPM values come from
# the original full ChIP processing. They use no sampled-read filter.
readout <- function(y,weights,chrom) {
  z <- profile_ratios(chrom,weights,y)
  library <- data.table(library=seq_len(ncol(y)),high=z$high,low=z$low,log_ratio=z$log2_ratio,
      nonzero_high=colSums(y[weights$high>0,,drop=FALSE]>0),
      nonzero_low=colSums(y[weights$low>0,,drop=FALSE]>0))
  list(summary=z,libraries=library)
}
records <- results <- omitted <- list()
for (i in seq_len(nrow(selectors_used))) {
  choice <- selectors_used[i]
  id <- with(choice,choice_id(region,condition,selector,rep))
  assignment <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  rows <- assignment$row0+1L
  chrom <- profiles$grid$chrom[rows]
  signals <- cell_profiles(profiles,rows,"QuiKO")[targets]
  for (rule in filters) for (assay_name in c("input","H3K36me3")) {
    signals[[paste(rule,assay_name,sep="_")]] <- sampled_counts(counts,rows,assay_name,rule)
  }
  for (method in adjustments) {
    w <- assignment$weights[[method]]
    tag <- choice[,.(region,selector,rep,match=method,n=length(rows),n_high=sum(w$high>0),n_low=sum(w$low>0))]
    measured <- lapply(signals,readout,weights=w,chrom=chrom)
    for (name in names(measured)) {
      label <- paste(id,method,name)
      records[[label]] <- cbind(tag,assay=name,measured[[name]]$libraries)
      deletion <- measured[[name]]$summary$omitted
      omitted[[label]] <- cbind(tag,assay=name,chrom=rownames(deletion),
                       rep1=deletion[,1L],rep2=deletion[,2L],rep3=deletion[,3L])
    }

    # 29sh11.3  Quantify variation across libraries and chromosomes ----
    # The Welch interval compares two independent triplicates. The
    # chromosome interval omits the same chromosome in all libraries
    # while holding selection and strata fixed. These intervals answer
    # different questions. Neither estimates variation across cell lines.
    for (rule in filters) {
      control <- measured[[paste0(rule,"_input")]]$summary
      ip_list <- list(resampled=measured[[paste0(rule,"_H3K36me3")]]$summary)
      if (rule=="mq3") ip_list <- c(ip_list,lapply(measured[targets],"[[","summary"))
      for (assay in names(ip_list)) {
        effect <- mean_difference(control,ip_list[[assay]])
        results[[paste(id,method,rule,assay)]] <- cbind(tag,filter=rule,IP=assay,effect)
      }
    }
  }
  cat(id,"eight readouts and five adjusted comparisons per matching rule\n")
}
estimates <- rbindlist(results)
print(estimates[region=="intergenic" & selector=="H3K27me3" & match=="adjusted",
        .(rep,filter,IP,input_mean,ip_mean,effect,low,high,chr_low,chr_high)])
write_precise(rbindlist(records),file.path(out,"shipman_input_libraries.tsv.gz"))
write_precise(estimates,file.path(out,"shipman_input_effects.tsv"))
write_precise(rbindlist(omitted),file.path(out,"input_chromosome_omissions.tsv.gz"))
cat("Saved all sampled and deposited IP-to-input comparisons in",out,"\n")
