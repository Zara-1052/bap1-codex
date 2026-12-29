# 94_scale_review/section_94n10_paired_precision.R
# Is the stated precision a requirement for each reaction or for a difference?
# Unit    A paired log2 difference, compared with the variability within a date.
# Inputs  28w adult H2AK119ub duplicate reactions, six-pair target, 10% and 15% effects.
# Outputs 94_scale_review/tables/{paired_precision.tsv,duplicate_support.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n10_paired_precision.R

source("94_scale_review/scale_inputs.R")
duplicates <- subset(read_scale("directed_differences.tsv","28_spike/tables/precision"),
                     mark=="H2AK119ub")
target <- c(10,15)
pairs <- 6L
alpha <- .05
requested <- .80
df <- pairs-1L

# 1. For comparable independent reactions the variance of their
# difference is twice the single-reaction variance. The historical
# duplicate estimator uses a zero expected difference.
print(duplicates)
width <- sqrt(mean(duplicates$second_minus_first^2)/2)
support <- data.frame(replicate_pairs=nrow(duplicates),observed_reaction=width,
      estimated_difference=sqrt(2)*width)
print(support)
save_scale(support,"duplicate_support.tsv")

# 2. A two-sided paired t test has two rejection tails. Solve for a
# standardized effect d with power .80 at six independent pairs.
# This is a precision calculation for a proposed design. The observed
# four dates are not six independent pairs of dates.
power_for <- function(d) {
  critical <- qt(1-alpha/2,df)
  ncp <- sqrt(pairs)*d
  pt(-critical,df,ncp=ncp)+pt(critical,df,ncp=ncp,lower.tail=FALSE)
}
d <- uniroot(function(z) power_for(z)-requested,c(0,2),tol=1e-12)$root
effect <- log2(1+target/100)
difference_sd <- effect/d
reaction_sd <- difference_sd/sqrt(2)
result <- data.frame(target,pairs,alpha,requested,d,effect,
      difference_sd,reaction_sd,implied_power=power_for(d),
      observed_sd=width,ratio_observed_to_required=width/reaction_sd,
      power_at_observed=power_for(effect/(sqrt(2)*width)))
print(result)
save_scale(result,"paired_precision.tsv")
cat("Saved the within-date and single-reaction requirements in",tables,"\n")
