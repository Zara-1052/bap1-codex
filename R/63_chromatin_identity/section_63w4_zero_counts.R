# 63_chromatin_identity/section_63w4_zero_counts.R
# How unusual is the zero-core fifth H2A.Z control under the stated sampling models?
# Unit    One library, one mark × stage × measurement type, and one reference definition
# Inputs  63i historical labels, 63w conditional count checks and per-label Pearson residual sums
# Outputs 63_chromatin_identity/tables/{dispersion_by_mark,zero_models,control_scope,zero_expectation}.tsv
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63w4_zero_counts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "63_chromatin_identity/tables"
d <- read.delim("63_chromatin_identity/historical/genotype_chromatin_full.tsv")
labels <- read.delim(file.path(out,"dispersion.tsv"))
earlier <- read.delim(file.path(out,"zero_probability.tsv"))
target <- filter(d,library=="H2AZ_adult_ctrl5")
stopifnot(nrow(target)==1L,target$core==0,all(earlier$flank==target$flank_B))

# 63w4.1  Pool scatter without forcing the two genotypes to agree
# A mark can have different mean core fractions by genotype. Adding
# within-label Pearson sums and dividing by their joint residual df
# allows a common dispersion while fitting both means separately.
# Flank A includes the promoter. Flank B excludes it.
named <- c("ATAC|adult|counts","H2AZ|P12|counts","H3K27me3|P12|counts","H3K36me3|adult|bigwig")
scatter <- labels %>% group_by(group,flank) %>%
  summarise(n_labels=n_distinct(label),n_libraries=sum(libraries),
    residual_df=sum(libraries-1L),sum_squares=sum(pearson),
    dispersion=sum_squares/residual_df,.groups="drop") %>%
  mutate(discussed=group %in% named)
print(filter(scatter,discussed,flank=="B"))
write_precise(scatter,file.path(out,"dispersion_by_mark.tsv"))

# 63w4.2  Condition on all four margins, as in the retention interval
# Let x be the number of core fragments among this library's 33
# observations. Given both row totals and both column totals, x has
# probability proportional to the product of two binomial coefficients
# times the relative odds raised to x. Compare retention of 1 and 1/2.
core <- target$core+target$core_ref
flank <- target$flank_B+target$flankB_ref
size <- target$core+target$flank_B
x <- seq.int(max(0L,size-flank),min(size,core))
probability_zero <- function(retained) {
  terms <- lchoose(core,x)+lchoose(flank,size-x)+x*log(retained)
  weights <- exp(terms-max(terms))
  weights[x==0]/sum(weights)
}
zero <- earlier %>%
  transmute(retention,core,flank,reference_core=target$core_ref,reference_flank=target$flankB_ref,
    given_library_total=probability_binomial,given_flank_depth=probability_poisson,
    given_both_margins=vapply(retention,probability_zero,numeric(1)))
print(zero)
write_precise(zero,file.path(out,"zero_models.tsv"))

# 63w4.3  Which control libraries had a usable comparator?
# The report used an approximate number of tests. Count observable
# libraries from the screen itself, leaving excluded rows visible.
# A track-only effective count differs from a directly observed fragment.
scope <- d %>% filter(label=="ctrl") %>%
  transmute(library,group,count_source,reference_libraries=n_refB,
    direct=!startsWith(count_source,"bigwig"),bam=count_source=="bam_fragments_collapsed",
    compared=!is.na(retB),core,flank_B,retB,retB_lo,retB_hi)
print(with(scope,table(count_source,compared)))
write_precise(scope,file.path(out,"control_scope.tsv"))

# 63w4.4  Compare the rough arithmetic across definitions
# If all tests had the same depth and reference as Ctrl5, the expected
# number of zeros would be n times its probability. This arithmetic
# cannot estimate the actual number of false genotype flags. The other
# libraries have different depths, marks and classification thresholds.
counts <- c(approximate_report=80L,bam_only=sum(scope$compared & scope$bam),
            all_fragment_counts=sum(scope$compared & scope$direct),including_tracks=sum(scope$compared))
null <- filter(zero,retention==1)
expectation <- data.frame(scope=names(counts),libraries=unname(counts),
  library_total=unname(counts)*null$given_library_total,
  flank_depth=unname(counts)*null$given_flank_depth,
  both_margins=unname(counts)*null$given_both_margins)
print(expectation)
write_precise(expectation,file.path(out,"zero_expectation.tsv"))
cat("Saved conditional zero probabilities, control membership and pooled scatter in",out,"\n")
