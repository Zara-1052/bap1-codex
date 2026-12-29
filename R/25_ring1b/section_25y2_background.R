# 25_ring1b/section_25y2_background.R
# Is local flank coverage a neutral reference for these core counts?
# Unit    Within-pair and pooled ratios of Bap1 Core to flank or quiet density.
# Inputs  25x3 widths and counts, 63 masked widths and 25g library fractions.
# Outputs 25_ring1b/tables/core/ enrichment and retention under each reference.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25y2_background.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
source("63_chromatin_identity/retention.R")
out <- "25_ring1b/tables"
destination <- file.path(out,"core")
data <- readRDS(file.path(out,"measurements.rds"))
widths <- fread("63_chromatin_identity/tables/masked_widths.tsv")
assay <- "25_assays/tables/share"
shares <- fread(file.path(assay,"library_shares.tsv"))[
  definition=="historical" & assay=="RING1B_adult" & route=="pairs"]
enrichment <- fread(file.path(assay,"library_enrichment.tsv"))[
  definition=="historical" & assay=="RING1B_adult" & route=="pairs" & dedup=="unique"]
territory <- fread(file.path(assay,"territory_shares.tsv"))[definition=="historical" & group=="quiet",fraction]
samples <- data$libraries
counts <- data$locus
stopifnot(nrow(shares)==16L,length(territory)==1L,!anyDuplicated(shares,by=c("sample","dedup")))

# 25y2.1  Place the core and flanks on an approximate genomic scale ----
# The historical enrichment mixed MAPQ 30 core and flank counts with
# MAPQ 15 autosomal depth and an approximate 2 Gb denominator. It also
# compared these with duplicate-collapsed mark enrichments. Keep the
# different denominators explicit when interpreting this diagnostic.
genome <- 2e9
per_base <- data$depth$frag_all_q15/genome
core_bp <- widths[region=="core",readable]
flank_bp <- widths[region %in% c("Ldist","prom","R"),sum(readable)]
order <- match(samples$sample,enrichment$sample)
stopifnot(!anyNA(order))
regional <- data.table(library=counts$library,core_bp,flank_bp,
                       core_enrich=counts$core_all/core_bp/per_base,
                       flank_enrich=counts$flank_all/flank_bp/per_base,
                       quiet_enrich=enrichment$e_quiet[order],me3_only_enrich=enrichment$e_me3_only[order])
print(regional)
write_precise(regional,file.path(destination,"enrichment.tsv"))

# 25y2.2  Replace the reference with a large number of quiet fragments ----
# Condition on the sum of the two core counts. With fixed relative
# exposures the odds of the exact binomial proportion estimate a
# Poisson rate ratio. This comparison ignores uncertainty in the quiet
# measurements. Test that assumption against the flanks in each pair.
quiet_interval <- function(k1,k0,e1,e0) {
  lo <- if (k1==0) 0 else qbeta(.025,k1,k0+1)
  hi <- if (k0==0) 1 else qbeta(.975,k1+1,k0)
  data.table(bg_retention=(k1/e1)/(k0/e0),bg_lo=lo/(1-lo)*e0/e1,bg_hi=hi/(1-hi)*e0/e1)
}
tests <- list(mut1="mut1",mut2="mut2","mut1+mut2"=c("mut1","mut2"),
              mut3="mut3",mut4="mut4","mut3+mut4"=c("mut3","mut4"),ctrl1="ctrl1")
reference <- list("ctrl2+3+4"=paste0("ctrl",2:4),all4ctrl=paste0("ctrl",1:4))
pairs <- pooled <- list()
for (tag in c("all","dedup")) {
  mode <- if (tag=="all") "with_duplicates" else "dedup"
  dedup_level <- if (tag=="all") "with_duplicates" else "unique"
  fractions <- shares[dedup==dedup_level]
  fractions <- fractions[match(samples$sample,sample)]
  stopifnot(identical(fractions$sample,samples$sample))
  core <- counts[[paste0("core_",tag)]]
  flank <- counts[[paste0("flank_",tag)]]
  for (version in c("printed","full")) {
    # Original review inputs had six significant figures. Preserve
    # that file boundary and calculate the full-precision result too.
    quiet <- fractions$s_quiet
    area <- territory
    if (version=="printed") {
      quiet <- reported(quiet,6)
      area <- reported(area,6)
    }
    exposure <- quiet/area*fractions$readable_total
    for (pair in unique(samples$pair)) {
      m <- samples$pair==pair & samples$cond=="mut"
      c <- samples$pair==pair & samples$cond=="ctrl"
      ci <- quiet_interval(core[m],core[c],exposure[m],exposure[c])
      pairs[[paste(version,tag,pair)]] <- data.table(version,counts=mode,pair=pair,
        core_ctrl=core[c],core_mut=core[m],flank_based_retention=(core[m]/flank[m])/(core[c]/flank[c]),
        background_based_retention=ci$bg_retention,bg_lo=ci$bg_lo,bg_hi=ci$bg_hi,
        flank_density_ratio_mut_over_ctrl=(flank[m]/exposure[m])/(flank[c]/exposure[c]))
    }

    # 25y2.3  Is one unusual control driving the pooled estimate? ----
    # Sum counts and exposures before taking ratios. Do not compare
    # a library with any control pool that includes itself.
    for (ref in names(reference)) {
      for (test in names(tests)) {
        m <- samples$id %in% tests[[test]]
        c <- samples$id %in% reference[[ref]]
        if (any(m & c)) next
        k1 <- sum(core[m])
        k0 <- sum(core[c])
        f1 <- sum(flank[m])
        f0 <- sum(flank[c])
        exact <- retained_odds(k1,f1,k0,f0,conditional=TRUE)
        flank_table <- data.table(version,counts=mode,reference=ref,test=test,core=k1,
               flank=f1,ref_core=k0,ref_flank=f0,flank_retention=exact[1],
               flank_lo=exact[2],flank_hi=exact[3])
        ci <- quiet_interval(k1,k0,sum(exposure[m]),sum(exposure[c]))
        pooled[[paste(version,tag,ref,test)]] <- cbind(flank_table,ci)
      }
    }
  }
}
by_pair <- rbindlist(pairs)
other <- rbindlist(pooled)
print(other[version=="full" & test=="mut1+mut2"])
write_precise(by_pair,file.path(destination,"background.tsv"))
write_precise(other,file.path(destination,"control_sets.tsv"))
cat("Saved reference comparisons in",destination,"\n")
