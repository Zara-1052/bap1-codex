# 97_meeting/section_97mt07_fixed_developmental_sites.R
# Why can an overlap deficit coexist with frequent adult loss?
# Unit: ordered pairs of H2AK119ub intervals on HTML 29. Eligible fixed
# developmental intervals, one vote each, on HTML 30.
# Inputs: 65x2–4 placement expectations, 65y sites and 65y4 adult edgeR fits.
# Outputs: tables/relocations.tsv, placement_coordinates.tsv,
# developmental_sites.tsv.gz and fixed_intervals.tsv.
# Working directory: research/R
# Rscript 97_meeting/section_97mt07_fixed_developmental_sites.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_meeting/tables"
placement <- "65_histones/05_placement"
fixed <- "65_histones/06_development/tables"
alpha <- .05
old <- read.delim(file.path(placement,"tables/pair_expectations.tsv"))
updated <- read.delim(file.path(placement,"coordinates/changes.tsv"))
sites <- read.delim(file.path(fixed,"sites.tsv.gz"))
models <- read.delim(file.path(fixed,"tests.tsv.gz"))

# 1. In HTML 29 only the developmental query moves. The prefix bug
# allowed starts outside the tested intervals. Compare the expected
# number of pairs under each start rule and the two orientations. One
# moved peak can overlap several adult targets.
matching_directions <- function(x) {
    x %>% filter(study=="S1G_candidate",geometry=="fullpeak",
        (startsWith(query,"Dev_") & startsWith(target,"GenoLate_")) |
        (startsWith(query,"GenoLate_") & startsWith(target,"Dev_")),
        sub(".*_","",query)==sub(".*_","",target)) %>%
        mutate(moves=ifelse(startsWith(query,"Dev_"),"development","adult"),
               old_excess=pairs-prefix_expected,legal_excess=pairs-legal_expected,
               reversed=sign(old_excess)!=sign(legal_excess))
}
relocated <- matching_directions(old)
print(select(relocated,query,target,n,hit_peaks,pairs,archived_mean,prefix_expected,
             legal_expected,reversed))
write_precise(relocated,file.path(out,"relocations.tsv"))

# 2. Correcting coordinates is a separate comparison. Keep the count
# and mask decisions associated with each release.
coordinates <- matching_directions(updated)
print(select(coordinates,variant,query,target,pairs,legal_expected,reversed))
write_precise(coordinates,file.path(out,"placement_coordinates.tsv"))

# 3. A fixed-site analysis includes developmental regions without an
# adult peak test. Use all measured adult comparisons for the denominator.
# The lab-reference depth fit ("none") has no additional TMM scaling.
adult <- models %>% filter(method=="none")
measured <- sites %>% left_join(adult,by=c("dev_id","region"),relationship="one-to-one") %>%
    mutate(developmental_loss=group=="dn",adult_loss=eligible & q<alpha & coefficient<0,
           tested_width=end-start)
stopifnot(!anyNA(measured$eligible),!anyNA(measured$adult_loss),nrow(measured)==nrow(adult))
print(count(measured,region,eligible,developmental_loss,adult_loss))
print(head(filter(measured,!eligible)))
write_precise(measured,file.path(out,"developmental_sites.tsv.gz"))

# 4. Hold developmental direction constant when shortening intervals.
# The summit panel has its own exclusions. Also show the H3K27me3-only
# subset where the reported excess at full width might have persisted.
rates <- function(d,context) {
    d %>% filter(eligible) %>% group_by(region) %>%
        summarise(scope=context,hit=sum(developmental_loss & adult_loss),
            n=sum(developmental_loss),others=sum(!developmental_loss & adult_loss),
            other_n=sum(!developmental_loss),pct=100*hit/n,other_pct=100*others/other_n,
            excess=pct-other_pct,.groups="drop")
}
prevalence <- bind_rows(rates(measured,"all"),rates(filter(measured,state=="me3_only"),"me3_only"))
print(prevalence)
print(count(filter(measured,region=="summit"),tested_width))
write_precise(prevalence,file.path(out,"fixed_intervals.tsv"))
cat("Saved pair and fixed-site populations separately in",out,"\n")
