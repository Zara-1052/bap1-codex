# 29_marker/section_29m16_reported_intervals.R
# Which uncertainty interval supports the reported H3K4me3 promoter check?
# Unit    A log2 ratio over three mutant libraries, plus two printed quantities.
# Inputs  29m06 no-peak comparisons, 29m08 H3K27me1 library effects,
#         29m12 position contrasts and the original marker_context.md labels.
# Outputs 29_marker/tables/report_corrections.tsv and k4_library_check.tsv.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m16_reported_intervals.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_marker/tables"
samples <- fread(file.path(out,"marker_parts_initial_libraries.tsv.gz"))
effects <- fread(file.path(out,"marker_parts_initial_effects.tsv"))
calls <- fread(file.path(out,"marker_checked_calls_rates.tsv"))
whole <- fread(file.path(out,"marker_checked_initial_effects.tsv"))

# 29m16.1  Use the same sampling unit on both ends of the interval ----
# The published comparison concerns density within the other regions.
# Rebuild the interior-to-promoter ratio for each H3K4me3 library.
k4 <- samples[first=="gain" & other=="other" & match=="position" &
              mark=="k4" & mode=="map30" & group=="mut" & area!="whole"]
stopifnot(!anyDuplicated(k4,by=c("key","area")))
ratios <- dcast(k4,key~area,value.var="level_other")
ratios[,log_ratio:=log2(interior/promoter)]
print(ratios)
n <- nrow(ratios)
estimate <- mean(ratios$log_ratio)
half <- qt(.975,n-1L)*sd(ratios$log_ratio)/sqrt(n)
library_limits <- estimate+c(-half,half)
row <- effects[first=="gain" & other=="other" & match=="position" & mark=="k4" &
       mode=="map30" & group=="mut" & area=="other_interior_over_promoter"]
stopifnot(n==3L,nrow(row)==1L,max(abs(library_limits-c(row$low,row$high)))<1e-10)
# The original upper bound of -3.72 agrees with the chromosome
# upper limit. Its lower bound of -4.02 agrees with the sample limit.
chromosome_limits <- c(row$chr_low,row$chr_high)
write_precise(ratios,file.path(out,"k4_library_check.tsv"))

# 29m16.2  Compute each display from the full-precision value ----
# One frequency ratio and one additional upper bound were rounded
# differently in the prose. Their source estimates remain unchanged.
none <- calls[first=="gain" & other=="loss" & population=="all" & method=="raw" &
              measure=="same_mut_none"]
relative <- (none$events_first/none$n_first)/(none$events_other/none$n_other)
ctrl <- whole[first=="gain" & other=="other" & population=="all" & method=="raw" &
              mark=="me1" & mode=="map30" & scale=="ratio" & comparison=="ctrl"]
stopifnot(abs(relative-none$ratio)<1e-12,nrow(ctrl)==1L)
result <- data.table(quantity=c("No peak in any mark, gains divided by losses in mutants",
  "Control H3K27me1 upper bound, log2 gain versus other",
  "Mutant H3K4me3 lower bound, log2 interior versus promoter in other",
  "Mutant H3K4me3 upper bound, log2 interior versus promoter in other",
  "Mutant H3K4me3 lower bound, log2 interior versus promoter in other",
  "Mutant H3K4me3 upper bound, log2 interior versus promoter in other"),
  unit=c("region","library","library","library","chromosome","chromosome"),
  published=c("3.61","0.264","-4.02","-3.72",NA_character_,NA_character_),
  exact=c(relative,ctrl$high,library_limits,chromosome_limits),digits=c(2L,3L,2L,2L,2L,2L))
result[,display:=sprintf(paste0("%.",digits,"f"),exact)]
result[,changed:=published!=display]
print(result)
write_precise(result,file.path(out,"report_corrections.tsv"))
cat("Saved distinct library and chromosome intervals in",out,"\n")
