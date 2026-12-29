# 25_ring1b/section_25y1_bap1_intervals.R
# How much can the floxed-core fragment counts establish about each pair?
# Unit    A library or a historical pair grouping, compared with controls.
# Inputs  25x3 core and flank counts, 63t read counts and 63 retention calculations.
# Outputs 25_ring1b/tables/core/ dispersion, pooled tests and direct intervals.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25y1_bap1_intervals.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("25_assays/excess_share.R")
out <- "25_ring1b/tables"
destination <- file.path(out,"core")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
inputs <- readRDS(file.path(out,"measurements.rds"))
d <- inputs$locus
samples <- inputs$libraries
direct <- inputs$core_bam
both_reads <- fread("63_chromatin_identity/initial/ring1b_reads.tsv")
stopifnot(identical(d$library,samples$sample),identical(direct$library,samples$id),
          identical(both_reads$bam,basename(samples$bamReads)))
control <- samples$cond=="ctrl"

# 25y1.1  Estimate variation between the controls ----
# Compare the odds of a core fragment inside the core-plus-flanks
# window. Pool control odds by counts. The Pearson statistic per
# degree of freedom inflates the variance when controls disagree.
# The half-count correction keeps the log odds finite for sparse data.
control_spread <- function(core,flank) {
  n <- (core+flank)[control]
  k <- core[control]
  fraction <- sum(k)/sum(n)
  pearson <- sum((k-n*fraction)^2/(n*fraction*(1-fraction)))
  max(1,pearson/(length(k)-1L))
}
approximate <- function(k1,f1,k0,f0,phi) {
  lor <- log((k1+.5)/(f1+.5))-log((k0+.5)/(f0+.5))
  se <- sqrt(1/(k1+.5)+1/(f1+.5)+1/(k0+.5)+1/(f0+.5))
  data.table(retention=exp(lor),lo_binom=exp(lor-1.96*se),hi_binom=exp(lor+1.96*se),
             lo_overdisp=exp(lor-1.96*se*sqrt(phi)),hi_overdisp=exp(lor+1.96*se*sqrt(phi)),
             phi_controls=phi)
}
core <- d$core_all
flank <- d$flank_all
reference <- control & samples$id!="ctrl1"
print(approximate(core[1],flank[1],sum(core[reference]),sum(flank[reference]),
                  control_spread(core,flank)))

# 25y1.2  Leave each tested control out of its own denominator ----
# Compare narrow and wide flanks. Also retain the original within-pair
# estimates so a single unusual control cannot disappear into a pool.
results <- within_pair <- list()
for (tag in c("all","dedup")) {
  core <- d[[paste0("core_",tag)]]
  for (width in c("flank","flankwide")) {
    flank <- d[[paste0(width,"_",tag)]]
    phi <- control_spread(core,flank)
    pooled_core <- sum(core[control])-core*control
    pooled_flank <- sum(flank[control])-flank*control
    results[[paste(tag,width)]] <- cbind(data.table(fragments=tag,flank_def=width,library=d$library,
                                                   core=core,flank=flank),
                                        approximate(core,flank,pooled_core,pooled_flank,phi))
    if (width=="flank") {
      within_pair[[tag]] <- cbind(data.table(fragments=tag,pair=samples$pair[control],
                           mut_core=core[!control],mut_flank=flank[!control],ctrl_core=core[control],
                           ctrl_flank=flank[control]),approximate(core[!control],flank[!control],
                                                                core[control],flank[control],phi))
    }
  }
}
spread <- rbindlist(results)
pairs <- rbindlist(within_pair)
print(spread[,.(phi=unique(phi_controls)),by=.(fragments,flank_def)])
print(pairs[,.(fragments,pair,retention,lo_binom,hi_binom)])
write_precise(spread,file.path(destination,"overdispersion.tsv"))
write_precise(pairs,file.path(destination,"paired_retention.tsv"))

# 25y1.3  Recreate the withdrawn pooling rationale ----
# The old names "detected" and "undetected" identify the original
# partition. Neither a large p value nor a shared chromatin response
# determines zygosity. Use conditional estimates for these sparse counts.
sets <- list("p1+p2 (undetected)"=c("p1","p2"),"p3+p4 (detected)"=c("p3","p4"))
measures <- list(fragments_all=d[,.(core_all,flank_all)],
                 fragments_dedup=d[,.(core_dedup,flank_dedup)],
                 bam_reads_both_mates=both_reads[,.(q30_core,q30_flank)])
pooled <- list()
for (label in names(sets)) {
  eligible <- samples$pair %in% sets[[label]]
  for (kind in names(measures)) {
    table <- measures[[kind]]
    mc <- sum(table[[1]][eligible & !control])
    mf <- sum(table[[2]][eligible & !control])
    cc <- sum(table[[1]][eligible & control])
    cf <- sum(table[[2]][eligible & control])
    odds <- retained_odds(mc,mf,cc,cf,conditional=TRUE)
    type <- if (kind=="fragments_dedup") "dedup" else "all"
    # The historical pooled interval reread phi rounded to four
    # significant figures. Save both interval versions explicitly.
    full <- unique(spread[fragments==type & flank_def=="flank",phi_controls])
    phi <- reported(full,4)
    se <- sqrt(1/mc+1/mf+1/cc+1/cf)
    value <- log(odds[1])
    pooled[[paste(label,kind)]] <- data.table(pairs=label,counts=kind,mut_core=mc,mut_flank=mf,
      ctrl_core=cc,ctrl_flank=cf,odds_ratio=odds[1],exact_lo=odds[2],exact_hi=odds[3],
      phi_controls=phi,wald_overdisp_lo=exp(value-1.96*se*sqrt(phi)),
      wald_overdisp_hi=exp(value+1.96*se*sqrt(phi)),
      excludes_full_recombination_0.35=odds[2]>.35,excludes_one_allele_0.6=odds[2]>.6 | odds[3]<.6,
      full_phi=full,full_lo=exp(value-1.96*se*sqrt(full)),full_hi=exp(value+1.96*se*sqrt(full)))
  }
}
pooled <- rbindlist(pooled)
print(pooled[,.(pairs,counts,odds_ratio,exact_lo,exact_hi,full_lo,full_hi)])
write_precise(pooled,file.path(destination,"pooled.tsv"))

# 25y1.4  Test the independent direct BAM count against several controls ----
# Fix the comparisons before looking at each interval. In particular,
# ctrl1 may influence both the within-pair and pooled references.
tests <- list(c("mut1","mut2"),"ctrl1",c("mut1","mut2"),c("mut3","mut4"),c("mut3","mut4"),
              "mut1","mut2","mut3","mut4")
other <- paste0("ctrl",2:4)
all_controls <- paste0("ctrl",1:4)
references <- list(other,other,all_controls,all_controls,other,"ctrl1","ctrl2","ctrl3","ctrl4")
evidence <- list()
for (tag in c("all","dedup")) {
  core <- direct[[paste0("core_",tag)]]
  flank <- direct[[paste0("flank_",tag)]]
  evidence[[tag]] <- rbindlist(lapply(seq_along(tests),function(i) {
    m <- direct$library %in% tests[[i]]
    c <- direct$library %in% references[[i]]
    stopifnot(!any(m & c))
    interval <- retained_odds(sum(core[m]),sum(flank[m]),sum(core[c]),sum(flank[c]),conditional=TRUE)
    data.table(counts=tag,test=paste(tests[[i]],collapse="+"),ref=paste(references[[i]],collapse="+"),
       core=sum(core[m]),flank=sum(flank[m]),ref_core=sum(core[c]),ref_flank=sum(flank[c]),
       OR=interval[1],lo=interval[2],hi=interval[3])
  }))
}
direct_odds <- rbindlist(evidence)
print(direct_odds[test=="mut1+mut2"])
write_precise(direct_odds,file.path(destination,"direct_retention.tsv"))
cat("Saved all core intervals in",destination,"\n")
