# 94_scale_review/section_94n06_percentile_rule.R
# Which 50 bp observations actually determined the lab plotting scale?
# Unit    One bin height and its frequency within a particular library.
# Inputs  24e2 input and plotted heights, 24f date totals and the lab normalization script.
# Outputs 94_scale_review/tables/{percentile_rule.tsv,positive_bins.tsv,
#         scale_by_date.tsv,upper_tail.tsv,zero_sensitivity.tsv}.
# From research/R on EC2 in mariner_env run
# Rscript 94_scale_review/section_94n06_percentile_rule.R

suppressPackageStartupMessages(library(data.table))
source("94_scale_review/scale_inputs.R")
trace <- "24_scale/tables/trace"
updated <- "23_peak_coordinates/tables/24_scale/trace"
sources <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                     "mariner_hi-c/lab/pipeline-scripts/media_normalization")
copies <- file.path(c(sources,"/media/rs_256/normalization/master_files"),"backup_backupnormalization.r")
mask <- fread(file.path(sources,"manual.mask.ultimate.bed"),header=FALSE,select=1:3)
catalog <- read_scale("version_hashes.tsv",trace)
dates <- sort(unique(catalog$date))

# 1. The phrase 'non-zero bins' needs a denominator. The stored lab
# program dropped a row only when every library had zero coverage.
# It took the 99th percentile directly, with no search for local maxima.
program <- readLines(copies[1],warn=FALSE)
rules <- c(66L,68L,72L,74L,75L,122L,126L,160L)
method <- data.frame(line=rules,text=program[rules],mask_intervals=nrow(mask),
            mask_bases=sum(mask$V3-mask$V2),md5=unname(tools::md5sum(copies[1])))
print(method[c("line","text")],row.names=FALSE)
stopifnot(length(unique(tools::md5sum(copies)))==1L)
save_scale(method,"percentile_rule.tsv")

# 2. Reconstruct each quantile from the number of bins at each height.
# Compare the recorded common support with a stricter calculation
# that drops zeros separately for each library. Both apply the same
# genomic mask and include chrX.
files <- file.path(trace,"chromosomes",paste0(c(chromosomes,"chrX"),".rds"))
heights <- rbindlist(lapply(files,function(file) {
  d <- readRDS(file)$frequency
  d[type=="input",.(n=sum(bins)),by=.(lib,height)]
}))
histogram <- heights[,.(n=sum(n)),by=.(lib,height)]
setorder(histogram,lib,height)
p99 <- function(height,n) {
  position <- 1+.99*(sum(n)-1)
  boundary <- cumsum(n)
  low <- height[which(boundary>=floor(position))[1]]
  high <- height[which(boundary>=ceiling(position))[1]]
  low+(position-floor(position))*(high-low)
}
print(head(histogram[lib=="Ctrl1"]))
q <- histogram[,{
  positive <- height>0
  observed <- p99(height,n)
  other <- p99(height[positive],n[positive])
  list(kept=sum(n),zeros=sum(n[height==0]),q99=observed,q99_positive=other,
       original_top=sum(n[height>=observed]),positive_top=sum(n[height>=other]))
},by=lib]
q[,factor_common:=q99/q99[lib=="Ctrl1"]]
q[,factor_individual:=q99_positive/q99_positive[lib=="Ctrl1"]]
q[,delta_log2:=log2(factor_common/factor_individual)]
q[,date:=catalog$date[match(lib,catalog$lib)]]
q[,genotype:=catalog$genotype[match(lib,catalog$lib)]]
print(q)
save_scale(q,"positive_bins.tsv")

# 3. A factor is a divisor. Change the divisor before rounding and
# subtract the average log2 multiplier in controls from that in mutants.
# This tests the meaning of 'non-zero' without claiming an alternative
# plotting run. The observed column comes from the final plotted tracks.
offset <- read_scale("offset_summary.tsv",trace)
sensitivity <- q[,.(change_before_rounding=mean(delta_log2[genotype=="mut"])-
                         mean(delta_log2[genotype=="ctrl"])),by=date][order(date)]
sensitivity[,observed:=offset$lab_offset_log2_total_rnorm[match(date,offset$date)]]
sensitivity[,hypothetical:=observed+change_before_rounding]
print(sensitivity)
save_scale(sensitivity,"zero_sensitivity.tsv")

# 4. Are gained peaks unusual among the high bins? The call set uses
# the same libraries, so this is a descriptive comparison. Also show
# what changes when the first base of each tested peak is restored.
high <- list()
for (version in c("original","workbook")) {
  path <- if (version=="original") trace else updated
  d <- read_scale("threshold_fractions.tsv",path)
  high[[version]] <- data.frame(version,subset(d,type=="rnorm",
      select=c(selection,lib,genotype,n_bins,f_ub_up,f_ub_down,f_me3_only,f_active)))
}
top <- do.call(rbind,high)
print(aggregate(f_ub_up~selection+genotype+version,top,range))
save_scale(top,"upper_tail.tsv")

# 5. The historical verification rounded each lab date to three
# decimal places. Preserve the original values beside the rounded ones.
spike <- subset(read_scale("date_differences.tsv","28_spike/tables/expansion"),mark=="H2AK119ub")
bg <- subset(read_scale("background_bins.tsv"),width==15000L)
scales <- data.frame(date=dates,depth=0,
      lab=offset$lab_offset_log2_total_rnorm[match(dates,offset$date)],
      ecoli=spike$diff_log2_mut_minus_ctrl[match(dates,spike$collection_date)],
      rle=bg$x_rle[match(dates,bg$date)],tmm=bg$x_tmm[match(dates,bg$date)],
      median=bg$x_median[match(dates,bg$date)])
stopifnot(!anyNA(scales))
scales$lab_printed <- round(scales$lab,3L)
print(scales)
save_scale(scales,"scale_by_date.tsv")
cat("Saved the percentile support and signed date offsets in",tables,"\n")
