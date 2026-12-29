# 62_mixture_critique/section_62u_fixed_support.R
# Does the mixture bound change because we add classes, or because we lose CpGs?
# Unit    A matched KR-minus-Ac reference contrast within one held-out assignment.
# Inputs  62q matched_reference_levels.tsv with fixed coverage across each panel.
# Outputs 62_mixture_critique/tables/coverage_sensitivity*.tsv and coverage_profile_differences.tsv.
# From research/R run   Rscript 62_mixture_critique/section_62u_fixed_support.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/dna_inputs.R")
input <- Sys.getenv("DNA_MATCH_OUTPUT",out)
levels <- read.delim(file.path(input,"matched_reference_levels.tsv"))
base <- c(seven,"P7","P21","P12_C")
expanded <- c(base,setdiff(twelve,seven))
keys <- c("mature","mode","model","suffix","screen_batch","held_sex","held_batch")
values <- c(expanded,"adult_C","adult_M")

# 1. Retain only the screens requiring P7 and P21. Match KR and Ac
# on all assignment labels, leaving the number of mature references
# defining shared CpGs explicit in 'mature'.
m <- levels %>% filter(early_refs)
kr <- m %>% filter(arm=="KR") %>% arrange(across(all_of(keys)))
ac <- m %>% filter(arm=="Ac") %>% arrange(across(all_of(keys)))
stopifnot(nrow(kr)==64L,!anyDuplicated(kr[keys]),identical(kr[keys],ac[keys]))
difference <- kr[values]-ac[values]
cards <- data.frame(kr[keys],n_KR=kr$windows,n_Ac=ac$windows,difference)
print(cards %>% filter(mode=="core",suffix==1,screen_batch==1,held_sex=="F"))
write_precise(cards,file.path(out,"coverage_profile_differences.tsv"))

# 2. In a held pair compare the KR-minus-Ac gap in controls with that
# in mutants. If the observed separation is larger than the full span
# of reference contrasts, the two mixtures would need total variation
# greater than one, which no pair of weight vectors can achieve.
profile_span <- function(gaps,panel) {
  v <- as.matrix(gaps[panel])
  stopifnot(all(is.finite(v)))
  observed <- gaps$adult_C-gaps$adult_M
  lo <- max.col(-v,ties.method="first")
  hi <- max.col(v,ties.method="first")
  span <- v[cbind(seq_len(nrow(v)),hi)]-v[cbind(seq_len(nrow(v)),lo)]
  stopifnot(all(span>0))
  data.frame(profiles=length(panel),observed,span,excess=observed-span,
             lower=panel[lo],upper=panel[hi],minimum_variation=observed/span)
}
# Use identical ten profiles on both sets of sites. Only the twelve-
# class support also permits the five extra profiles to enter the range.
support <- function(gaps) {
  all_ten <- data.frame(kr[keys],profile_span(gaps,base))
  i <- kr$mature==12
  all_fifteen <- data.frame(kr[i,keys],profile_span(gaps[i,],expanded))
  bind_rows(all_ten,all_fifteen) %>% arrange(across(all_of(keys)),profiles)
}
sensitivity <- support(difference)
summary <- sensitivity %>% group_by(mature,mode,model,profiles) %>%
  summarise(across(c(observed,span,excess,minimum_variation),mean),.groups="drop")
print(summary)
write_precise(sensitivity,file.path(out,"coverage_sensitivity.tsv"))
write_precise(summary,file.path(out,"coverage_sensitivity_summary.tsv"))

# 3. Preserve the historical text handoff independently of the
# full-precision result. Each arm was printed before subtraction.
handoff <- function(x) {
  restore <- function(v) {
    v[!is.na(v)] <- as.numeric(sprintf("%.11g",v[!is.na(v)]))
    v
  }
  as.data.frame(lapply(x[values],restore))
}
prior_order <- support(handoff(kr)-handoff(ac))
write_precise(prior_order,file.path(out,"coverage_sensitivity_handoff.tsv"))
cat("Saved",nrow(sensitivity),"assessments of fixed CpG support in",out,"\n")
