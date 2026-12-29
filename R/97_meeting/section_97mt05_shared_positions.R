# 97_meeting/section_97mt05_shared_positions.R
# Can a change in the mixture of normal ages reproduce the adult separation?
# Unit: a profile within one of eight control assignments. Modified CG (%).
# Inputs: 88m15 common CpGs, 88m16 chromosome sums and resampling counts,
# 47f disjoint age projections. Outputs: tables/normal_profiles.tsv,
# exchange_by_assignment.tsv, exchange.tsv and age_alignment.tsv.
# Working directory: research/R
# Rscript 97_meeting/section_97mt05_shared_positions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_meeting/tables"
maturation <- "88_maturation/tables"
levels <- read.delim(file.path(maturation,"extended_levels.tsv"))
totals <- read.delim(file.path(maturation,"extended_sums.tsv.gz"))
draws <- readRDS(file.path(maturation,"chromosome_draws.rds"))
external <- c("P7","P21","Granule","weeks7a","weeks7b","weeks79a","weeks79b")
normal <- c(external,"P12_C","adult_C")
samples <- c(normal,"P12_M","adult_M")
example <- "w11F"

# 1. Each arm now has to have measurable cytosines across studies.
# Compare Ac minus KR in a single genotype first. The 15.54-point
# separation in the slide is a mutant gap before subtraction of controls.
per_arm <- levels %>% filter(band %in% c("core","outer")) %>%
    select(assignment,arm,band,all_of(samples)) %>%
    tidyr::pivot_longer(all_of(samples),names_to="profile",values_to="modified")
stopifnot(!anyDuplicated(per_arm[c("assignment","arm","band","profile")]))
per_profile <- per_arm %>% tidyr::pivot_wider(names_from=arm,values_from=modified) %>%
    mutate(gap=Ac-KR) %>% select(assignment,profile,band,gap) %>%
    tidyr::pivot_wider(names_from=band,values_from=gap) %>%
    mutate(adjusted=core-outer)
print(filter(per_profile,assignment==example))
profiles <- per_profile %>% group_by(profile) %>%
    summarise(across(c(core,outer,adjusted),mean),assignments=n(),.groups="drop") %>%
    mutate(allowed=profile %in% normal,external=profile %in% .env$external,
           plotted=sub("^(weeks[0-9]+)[ab]$","\\1",profile))
stopifnot(all(profiles$assignments==8L))
print(profiles)
write_precise(profiles,file.path(out,"normal_profiles.tsv"))

# 2. If each profile contributes one proportion to all positions, any
# mixture lies in the observed range of the adjusted gaps. Giving every
# assignment a fresh choice of extrema makes this a generous bound.
by_assignment <- per_profile %>% group_by(assignment) %>%
    summarise(early=adjusted[profile=="P12_M"]-adjusted[profile=="P12_C"],
        adult=adjusted[profile=="adult_M"]-adjusted[profile=="adult_C"],
        minimum=min(adjusted[profile %in% normal]),maximum=max(adjusted[profile %in% normal]),
        permitted=maximum-minimum,excess=adult-permitted,.groups="drop")
print(by_assignment)
write_precise(by_assignment,file.path(out,"exchange_by_assignment.tsv"))

# 3. Keep entire chromosomes together and reuse the recorded multiplicities.
# A chromosome can be drawn more than once. Recompute weighted means and
# extrema in every draw. Row 1 uses each chromosome once. These intervals
# quantify genomic variation with tissue pools fixed.
stopifnot(ncol(draws)==19L,all(draws[1,]==1),all(rowSums(draws)==19))
weighted_profile <- function(rows,arm_name,band_name) {
    a <- rows[rows$arm==arm_name & rows$band==band_name,]
    a <- a[order(a$chrom),]
    stopifnot(identical(a$chrom,1:19))
    mass <- as.numeric(draws %*% a$weight)
    if (any(mass<=0)) stop("Empty resampled arm ",arm_name," ",band_name)
    (draws %*% as.matrix(a[samples]))/mass
}
contrasts <- function(rows) {
    core <- weighted_profile(rows,"Ac","core")-weighted_profile(rows,"KR","core")
    outer <- weighted_profile(rows,"Ac","outer")-weighted_profile(rows,"KR","outer")
    d <- core-outer
    permitted <- apply(d[,normal],1,function(v) diff(range(v)))
    adult <- d[,"adult_M"]-d[,"adult_C"]
    early <- d[,"P12_M"]-d[,"P12_C"]
    cbind(early,adult,permitted,excess=adult-permitted)
}
per_draw <- lapply(split(totals,totals$assignment),contrasts)
averages <- Reduce(`+`,per_draw)/length(per_draw)
intervals <- apply(averages[-1,,drop=FALSE],2,quantile,c(.025,.975))
exchange <- data.frame(term=colnames(averages),estimate=averages[1,],
    lo=intervals[1,],hi=intervals[2,],resamples=nrow(averages)-1L)
print(exchange)
write_precise(exchange,file.path(out,"exchange.tsv"))

# 4. A different statement on the same HTML page concerns the adult
# share across *all* eligible 25 kb intervals. Separate control halves
# in the normal trajectory and genotype response avoid shared noise.
projection <- read.delim("47_progression/tables/projection.tsv.gz")
age <- projection %>% filter(panel=="grid",centered,method=="disjoint",
    predictor=="D",response=="a",metric %in% c("share","total")) %>%
    select(metric,n,slope,fraction,fraction_lo,fraction_hi)
stopifnot(nrow(age)==2L)
print(age)
write_precise(age,file.path(out,"age_alignment.tsv"))
cat("Saved normal profiles, exchange limits and the distinct 25 kb projection in",out,"\n")
