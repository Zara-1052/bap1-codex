# 29_shipman/input_profiles.R
# Use explicit library labels so that summing over rows cannot silently
# mix samples, mapping references, filters or antibodies.
source("29_shipman/profile_ratios.R")
sampled_counts <- function(counts,rows,assay,filter,reference="hard",replicates=1:3) {
  names <- paste(reference,filter,assay,replicates,sep="_")
  absent <- setdiff(names,colnames(counts))
  if (length(absent)) stop("Missing mapping ",paste(absent,collapse=", "))
  counts[rows,names,drop=FALSE]
}
# The table and leave-one-chromosome-out matrix have the same library
# order. This makes the sign of IP minus input explicit.
mean_difference <- function(input,ip) {
  result <- welch_effect(input$log2_ratio,ip$log2_ratio)
  estimates <- rowMeans(ip$omitted)-rowMeans(input$omitted)
  half <- chromosome_limit(estimates)
  cbind(data.table(input_mean=mean(input$log2_ratio),ip_mean=mean(ip$log2_ratio)),
         result,chr_low=result$effect-half,chr_high=result$effect+half)
}
