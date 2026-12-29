# 29_shipman/section_29sh12_paired_references.R
# Does restoring the masked mouse sequence remove the high-to-low difference in coverage?
# Unit    the same three read draws measured on the laboratory and full mouse indexes
# Inputs  29sh04 assignments, 29sh10 paired counts and the 27f reference-difference intervals
# Outputs paired input and IP estimates, changed contrast and chromosome intervals with exact mask fractions
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh12_paired_references.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")
source("29_shipman/reference_contrasts.R")
source("27_esc/window_features.R")
grid <- profiles$grid
missing_runs <- fread(file.path(out,"alignment_inputs.tsv"))[supplied==FALSE]
print(missing_runs[,.(reference,accession)])
stopifnot(all(c("full_mq30_input_1","full_mq30_input_2","full_mq30_H3K36me3_1") %in% colnames(counts)))

# 29sh12.1  Test a mapping explanation before interpreting target binding ----
# Quantify the additional positions masked as N on the laboratory
# reference. The primary panel already excludes assembly gaps and Ns
# on the complete mm10 sequence. Recovery can differ within that panel.
grid[,hidden_bp:=0]
for (chr in unique(grid$chrom)) {
  excluded <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(chr,".rds")))
  grid[chrom==chr,hidden_bp:=hidden_bases(excluded,start,end)]
}
grid[,hidden:=hidden_bp/(end-start)]
stopifnot(all(grid$hidden>=0 & grid$hidden<=1))
print(grid[valid==TRUE,.(windows=.N,hidden_fraction=mean(hidden)),by=intergenic_far])
write_precise(grid[,.(row0,chrom,start,end,hidden_bp,hidden)],file.path(out,"reference_mask.tsv.gz"))

# 29sh12.2  Keep only the common three samples in the paired comparison ----
# Compare within-reference IP1 minus mean(input1, input2). Report the
# six-sample estimate separately, to avoid mistaking sample selection
# for the influence of the reference. No biological replicate interval
# is estimable for one IP. Delete the same chromosome on both sides.
first <- readRDS(file.path(out,"matches/intergenic_QuiKO_H3K27me3_1.rds"))
rows <- first$row0+1L
values <- paired_signal(counts,rows,"mq30")
print(colnames(values))
comparison <- profile_ratios(grid$chrom[rows],first$weights$adjusted,values)
print(three_sample_contrast(comparison))

# 29sh12.3  Compare all measurements on the same high and low windows ----
# The selector and the alternative mark used for conditioning are
# averaged or thresholded in double precision as in 29sh04. Keep the
# earlier single-precision comparison separate in 29sh12b.
associations <- per_library <- jac <- masks <- list()
for (i in seq_len(nrow(selectors_used))) {
  tag <- selectors_used[i]
  id <- with(tag,choice_id(region,condition,selector,rep))
  plan <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  rows <- plan$row0+1L
  selected <- grid[rows]
  for (adjust in adjustments) {
    w <- plan$weights[[adjust]]
    info <- tag[,.(region,selector,selector_rep=rep,match=adjust)]
    masks[[paste(id,adjust)]] <- cbind(info,hidden_high=sum(w$high*selected$hidden),
                                           hidden_low=sum(w$low*selected$hidden))
    for (rule in filters) {
      key <- paste(id,adjust,rule)
      signal <- paired_signal(counts,rows,rule)
      effect <- profile_ratios(selected$chrom,w,signal)
      earlier <- mean(effect$log2_ratio[c(3,5,6)])-mean(effect$log2_ratio[c(1,2,4)])
      label <- cbind(info,method=rule,n=nrow(selected),upper=sum(w$high>0),lower=sum(w$low>0))
      associations[[key]] <- cbind(label,three_sample_contrast(effect),hard_six_prior=earlier)
      per_library[[key]] <- cbind(label,data.table(library=colnames(signal),high=effect$high,low=effect$low,
                log_ratio=effect$log2_ratio,nonzero_high=colSums(signal[w$high>0,,drop=FALSE]>0),
                nonzero_low=colSums(signal[w$low>0,,drop=FALSE]>0)))
      z <- effect$omitted
      hard <- z[,3L]-rowMeans(z[,1:2,drop=FALSE])
      full <- z[,9L]-rowMeans(z[,7:8,drop=FALSE])
      jac[[key]] <- cbind(label,chrom=rownames(z),hard=hard,full=full,change=full-hard)
    }
  }
  cat(id,"paired reference effects completed\n")
}
impact <- rbindlist(associations)
print(impact[region=="intergenic" & selector=="H3K27me3" & match=="adjusted" & method=="mq30",
          .(selector_rep,index,input_1,input_2,ip_1,estimate,chr_low,chr_high,hard_six_prior)])
write_precise(impact,file.path(out,"shipman_subset_contrasts.tsv"))
write_precise(rbindlist(per_library),file.path(out,"reference_samples.tsv.gz"))
write_precise(rbindlist(jac),file.path(out,"reference_omissions.tsv.gz"))
write_precise(rbindlist(masks),file.path(out,"mask_fraction_by_selection.tsv"))
cat("Saved the observed three-library sensitivity in",out,"\n")
