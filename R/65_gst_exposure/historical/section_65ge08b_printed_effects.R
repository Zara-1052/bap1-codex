# 65_gst_exposure/historical/section_65ge08b_printed_effects.R
# Does storing the gene estimates to ten significant digits change the comparison?
# Unit    One GST definition and one signed DNA difference.
# Inputs  65ge04 original-coordinate genes and 65ge08 full-precision summaries.
# Outputs 65_gst_exposure/historical/{printed_effects,precision_effects,
#         printed_omissions}.tsv.
# From research/R run
# Rscript 65_gst_exposure/historical/section_65ge08b_printed_effects.R

source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/opportunity.R")
source("65_gst_exposure/local_effects.R")
folder <- "65_gst_exposure/historical"
genes <- read_local("eligibility_analyzed.tsv.gz")
summary <- read_local("eligibility_magnitudes.tsv")

# 1. The archive's equivalence export stored ten significant figures.
# The measured pool percentages remain available at higher precision.
fields <- c("mc_delta","hmc_delta","modc_delta")
for (field in fields) genes[[field]] <- as.numeric(sprintf("%.10g",genes[[field]]))
effects <- lapply(seq_len(nrow(summary)),function(i) {
  flag <- summary$flag[i]
  effect_size(gst_definition(genes,flag),flag,summary$mark[i])
})
earlier <- do.call(rbind,lapply(effects,"[[","summary"))
print(head(earlier))
write_precise(earlier,file.path(folder,"printed_effects.tsv"))
write_precise(do.call(rbind,lapply(effects,"[[","omitted")),file.path(folder,"printed_omissions.tsv"))

# 2. Compare the interval, signs and the two group means separately.
changes <- data.frame(summary[c("flag","mark")],
   mean_gain=summary$gain_mean-earlier$gain_mean,mean_other=summary$other_mean-earlier$other_mean,
   change=summary$gap-earlier$gap,lo=summary$lo-earlier$lo,hi=summary$hi-earlier$hi,
   positive_gain=summary$gain_positive-earlier$gain_positive,
   positive_other=summary$other_positive-earlier$other_positive)
print(changes)
write_precise(changes,file.path(folder,"precision_effects.tsv"))
cat("Saved the original ten-digit input sensitivity in",folder,"\n")
