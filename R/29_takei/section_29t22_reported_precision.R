# 29_takei/section_29t22_reported_precision.R
# How should the regional prediction results be shown to three decimals?
# Unit    A Q² estimate or a chromosome interval endpoint.
# Inputs  29t16 and 29t20b per-chromosome prediction errors and draws.
# Outputs 29_takei/tables/transfer/report_corrections.tsv with both displays.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t22_reported_precision.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_takei/tables/transfer"
model <- fread(file.path(out,"takei_median_errors.tsv.gz"))[target=="me3_d" &
              first=="Granule_all" & second=="baseline"]
depth <- fread(file.path(out,"takei_depth_per_chrom.tsv.gz"))
draws <- as.matrix(fread(file.path(out,"takei_median_prediction_draws.tsv.gz")))
matched <- as.matrix(fread(file.path(out,"depth_chromosome_draws.tsv.gz")))

# 29t22.1  Reassemble Q² and the chromosome endpoints from the errors ----
# Sum held-out errors over all regions before division. Intervals
# resample chromosome contributions with unchanged fitted predictions.
sequence <- model[adjust=="minimal" & population=="regional"]
score <- 1-sum(sequence$error1)/sum(sequence$sum_squares)
normal <- model[adjust=="normal" & population=="regional"]
joint <- model[adjust=="joint" & population=="single"]
recalculate <- function(x) {
  stopifnot(identical(colnames(draws),x$chrom))
  gain <- (draws%*%(x$error2-x$error1))/(draws%*%x$sum_squares)
  as.numeric(quantile(gain,c(.025,.975),type=7))
}
reference <- recalculate(normal)
site <- recalculate(joint)

# 29t22.2  Average all twelve matched draws before chromosome resampling ----
setnames(depth,"repeat","iteration")
repeated <- depth[other=="Purkinje" & target=="k36me2_d" & adjust=="context" & iteration>=0L,
    .(difference=mean(difference),denominator=mean(denominator),n=.N),by=chrom]
repeated <- repeated[match(colnames(matched),chrom)]
stopifnot(all(repeated$n==12L))
advantage <- (matched%*%repeated$difference)/(matched%*%repeated$denominator)
lower <- as.numeric(quantile(advantage,.025,type=7))
result <- data.table(response=c(rep("H3K27me3",3L),"H3K36me2"),
      population=c("regional","regional","single","regional"),
      model=c("sequence with images","normal plus images","joint plus images","context at matched depth"),
      measure=c("Q2","delta lower","delta upper","advantage over Purkinje lower"),
      written=c("0.167","0.003","0.004","0.024"),
      full_precision=c(score,reference[1L],site[2L],lower))
result[,corrected:=sprintf("%.3f",full_precision)]
print(result)
write_precise(result,file.path(out,"report_corrections.tsv"))
cat("Saved differences affecting three-decimal displays in",out,"\n")
