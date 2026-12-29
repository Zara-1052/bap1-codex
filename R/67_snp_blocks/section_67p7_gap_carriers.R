# 67_snp_blocks/section_67p7_gap_carriers.R
# At which part of the gap does the alternative marker set separate mutants from controls?
# Unit    A library and segment before choosing the deepest sample per animal.
# Inputs  Retained raw and capped minority-site summaries or full-site 67p6, and 67h identities.
# Outputs 67_snp_blocks/regional/{gap_44_49_per_library,gap_choices,gap_tests,gap_pooled,gap_private}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67p7_gap_carriers.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/review_calls.R")
restored <- Sys.getenv("SNP_REGIONAL_INPUT","")
input <- if (nzchar(restored)) restored else "../reviews/opus_audit/snp_blocks/verify/results"
classes <- if (nzchar(restored)) input else file.path(input,"k6")
out <- Sys.getenv("SNP_REGIONAL_OUTPUT","67_snp_blocks/regional")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
labels <- animal_labels(libraries,animals)
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. The pooled 3–5-strain fractions motivated a lower carrier
# threshold. This is exploratory. Keep classes with B6-substrain
# variants in this pooled view, independently of the later exclusion.
x <- data.table::fread(file.path(classes,"gap_44_49.tsv"),select=c("cls","genotype","nalt","n","sites"),
                        data.table=FALSE)
x$alt_frac <- x$nalt/x$n
print(x)
y <- read.delim(file.path(classes,"gap_44_49_private.tsv"))
y$fraction <- y$alt/y$reads
print(subset(y,genotype=="mut"))
write_precise(x,file.path(out,"gap_pooled.tsv"))
write_precise(y,file.path(out,"gap_private.tsv"))

# 2. The next test used one through five classical strains at
# positions with both B6 substrains REF. Capped depth is distinct
# from unadjusted reads. Never redivide a capped fraction by depth.
fields <- c("lib","segment","alt","reads","alt_frac_capped","reads_capped")
d <- data.table::fread(file.path(input,"gap_44_49_per_library.tsv"),select=fields,
                        data.table=FALSE,na.strings=c("","NA"))
j <- match(d$lib,labels$lib)
stopifnot(!anyNA(j),!anyDuplicated(d[c("lib","segment")]),all(table(d$lib)==5L))
d$genotype <- labels$genotype[j]
d$animal <- labels$animal[j]
d$call <- with(d,ifelse(reads_capped<100,"unmeasured",
          ifelse(alt_frac_capped>=.05,"carrier",ifelse(alt_frac_capped<.02,"B6","ambiguous"))))
print(subset(d,lib=="ATACmut1"))
write_precise(d,file.path(out,"gap_44_49_per_library.tsv"))

# 3. Use the deepest library in the segment. Recover the historical
# table, then assign *all* ambiguous observations to carriers as
# a sensitivity, including ATACmut1 where applicable.
selected <- tests <- list()
for (segment in unique(d$segment)) {
  eligible <- choose_library(d[d$segment==segment,],"reads_capped")
  selected[[segment]] <- eligible
  primary <- test_library_choice(eligible)
  alternative <- eligible
  alternative$call[alternative$call=="ambiguous"] <- "carrier"
  relaxed <- test_library_choice(alternative)
  tests[[segment]] <- data.frame(segment,primary,
     mut_including_ambig=relaxed$mut_carrier,ctrl_including_ambig=relaxed$ctrl_carrier,
     p_ambig_as_carrier=relaxed$fisher_p_ambig_as_noncarrier)
}
tests <- do.call(rbind,tests)
print(tests[c("segment","mut_carrier","mut_ambig","ctrl_carrier","ctrl_ambig",
              "fisher_p_ambig_as_noncarrier","p_ambig_as_carrier")])
write_precise(do.call(rbind,selected),file.path(out,"gap_choices.tsv"))
write_precise(tests,file.path(out,"gap_tests.tsv"))
cat("Saved the five exploratory comparisons to",out,"\n")
