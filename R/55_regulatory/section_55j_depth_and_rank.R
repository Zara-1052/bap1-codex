# 55_regulatory/section_55j_depth_and_rank.R
# At identical CpGs, does the upper third of normal change differ from the lower third?
# Unit: one window after retaining at least three calls per strand in every deep EM pool.
# Inputs: 55h integer counts, 55i assignment estimates, 55b2 weights and delivered EM ZIP.
# Outputs: 55_regulatory/audit/{shared_em.rds,depth_assignments.tsv,depth_results.tsv,rank_omissions.rds}
# Working directory: research/R
# Rscript 55_regulatory/section_55j_depth_and_rank.R

source("55_regulatory/shared_coverage.R")
audit <- "55_regulatory/audit"
archive <- Sys.getenv("BAP1_EM_ARCHIVE","../investigations/em_strands/input/cg_strands.zip")
data.table::setDTthreads(1L)
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
calibration <- read.delim("55_regulatory/tables/calibration_gain_quadratic.tsv")
weights <- readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
prior <- read.delim(file.path(audit,"assignments.tsv"))
x <- audit_data(audit)

# 1. Re-read coverage from the original bytes and align with adult evoC
# by tissue identity. Keep the measured EM percentages at two decimals.
shared <- shared_positions(x,libraries,archive)
saveRDS(shared,file.path(audit,"shared_em.rds"))
use <- shared$take
print(shared$samples)
cat(length(use),"sites with shared support out of",length(x$site),"CpGs\n")

# 2. Rank using three other controls before restricting the observations.
# Each window contributes its high-minus-low difference only if both
# rank groups have an assayed CpG, including boundary fractions.
by_screen <- records <- list()
for (i in seq_len(nrow(calibration))) {
  role <- pool_roles(calibration[i, ],libraries)
  screen <- role$screen
  sex <- role$sex
  w <- subset_fit(weights,role,"core","calibrated")
  ref <- reference_profile(x,role)
  rank <- thirds(ref[,2]-ref[,1],x$window)
  j <- role$held[3]
  obs <- cbind(evoC=x$values$total[use,j+4]-x$values$total[use,j],
       EM=shared$percent[,j-4]-shared$percent[,j-8],
       evoC_depth=log2(x$depth[use,j+4]/x$depth[use,j]),
       EM_depth=log2(shared$n[,j-4]/shared$n[,j-8]))
  base <- site_means(obs,shared$site)
  high <- site_means(obs,shared$site,rank$high[use])
  low <- site_means(obs,shared$site,rank$low[use])
  common <- intersect(rownames(high),rownames(low))
  gap <- high[common, ,drop=FALSE]-low[common, ,drop=FALSE]
  estimates <- list()
  for (group in c("KR","Ac")) {
    parts <- list()
    for (metric in c("all","high_low")) {
      chosen <- if (metric=="all") base else gap
      eligible <- represented_windows(chosen,w,x$windows)
      z <- window_summary(eligible,group)
      parts[[metric]] <- z$values
      if (metric=="all") {
        earlier <- prior[prior$test=="core_calibrated_EM3" & prior$sex==sex &
                           prior$screen==screen & prior$arm==group, ]
        stopifnot(nrow(earlier)==1L,abs(z$values[1,"evoC"]-earlier$total_adult)<1e-8,
                  abs(z$values[1,"EM"]-earlier$EM_adult)<.01)
      }
      records[[length(records)+1L]] <- data.frame(screen,sex,group,metric,windows=z$windows,
            ess=z$ess,mass=z$mass,as.list(z$values[1, ]))
    }
    colnames(parts$high_low) <- paste0("gap_",colnames(parts$high_low))
    estimates[[group]] <- cbind(parts$all,parts$high_low)
  }
  estimates$contrast <- estimates$KR-estimates$Ac
  by_screen[[i]] <- estimates
}

# 3. Average paired differences and every chromosome omission on the
# same eight assignments. The gap for depth is in log2 units.
rows <- list()
for (group in c("KR","Ac","contrast")) {
  values <- lapply(by_screen,"[[",group)
  first <- do.call(rbind,lapply(values,function(m) m[1, ]))
  result <- genomic_interval(Reduce("+",values)/8)
  names(result)[2] <- "estimate"
  rows[[group]] <- data.frame(group,result,minimum=apply(first,2,min),maximum=apply(first,2,max),row.names=NULL)
}
print(rows$contrast)
saveRDS(by_screen,file.path(audit,"rank_omissions.rds"))
write_precise(dplyr::bind_rows(records),file.path(audit,"depth_assignments.tsv"))
write_precise(dplyr::bind_rows(rows),file.path(audit,"depth_results.tsv"))
cat("Saved rank and depth comparisons in",audit,"\n")
