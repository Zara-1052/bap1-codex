# 55_regulatory/section_55k_coverage_selection.R
# Does the separation persist when mutant/control depth ratios are similar?
# Unit: a shared CpG within a positively weighted window in one assignment.
# Inputs: 55h integer counts, 55j shared EM observations and 55b2 weights.
# Outputs: 55_regulatory/audit/coverage_{assignments,results}.tsv, coverage_omissions.rds
# and coverage_choices.tsv.gz.
# Working directory: research/R
# Rscript 55_regulatory/section_55k_coverage_selection.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/shared_coverage.R")
audit <- "55_regulatory/audit"
depth_ratio <- 1.2
weights <- readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
shared <- readRDS(file.path(audit,"shared_em.rds"))
calibration <- read.delim("55_regulatory/tables/calibration_gain_quadratic.tsv")
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
x <- audit_data(audit)
use <- shared$take

# 1. Separate callable, modified and unmodified observations. EM sums
# depths over strands but averages its two reported percentages equally.
assays <- list(evoC=list(n=x$depth[use,9:16],m=x$counts[use,9:16,3],percent=x$values$total[use,9:16]),
               EM=shared[c("n","m","percent")])
tests <- c("all","evoC","EM","both")
assignments <- selections <- contributions <- list()
for (i in seq_len(nrow(calibration))) {
  role <- pool_roles(calibration[i, ],libraries)
  j <- role$held[3]-8L
  w <- subset_fit(weights,role,"core","calibrated")
  represented <- shared$site %in% w$site
  # 2. Within each chemistry, center at the geometric mean ratio
  # over the represented CpGs of both arms. Each site has one vote
  # here. Conditioning on mutant coverage can itself induce selection.
  choice <- list(all=rep(TRUE,length(use)))
  values <- list()
  for (name in names(assays)) {
    obs <- assays[[name]]
    lr <- log2(obs$n[,j+4L]/obs$n[,j])
    relative <- lr-mean(lr[represented])
    choice[[name]] <- abs(relative)<=log2(depth_ratio)
    values[[paste0(name,"_lr")]] <- lr
    values[[paste0(name,"_T")]] <- obs$percent[,j+4L]-obs$percent[,j]
    values[[paste0(name,"_control")]] <- obs$percent[,j]
    counts <- list(all=obs$n,modified=obs$m,unmodified=obs$n-obs$m)
    for (label in names(counts)) {
      stopifnot(min(counts[[label]])>=0)
      values[[paste(name,label,"control",sep="_")]] <- counts[[label]][,j]
      values[[paste(name,label,"mutant",sep="_")]] <- counts[[label]][,j+4L]
    }
  }
  choice$both <- choice$evoC & choice$EM
  selections[[i]] <- data.frame(screen=role$screen,sex=role$sex,site=shared$site,
                          pos=x$pos[use],represented,evoC=choice$evoC,EM=choice$EM,both=choice$both)
  data <- do.call(cbind,values)

  # 3. The mean of site log ratios differs from the log ratio of
  # weighted group means. Keep both for total depth. Only the latter
  # is defined for individual components that can have zero counts.
  records <- list()
  for (test in tests) {
    include <- choice[[test]]
    means <- site_means(data[include, ],shared$site[include])
    eligible <- represented_windows(means,w,x$windows)
    groups <- list()
    for (arm in c("KR","Ac")) {
      calc <- window_summary(eligible,arm)
      y <- calc$values
      results <- list()
      for (name in names(assays)) {
        for (label in c("lr","T","control")) {
          key <- paste0(name,"_",label)
          results[[key]] <- y[,key]
        }
        for (label in c("all","modified","unmodified")) {
          key <- paste0(name,"_",label)
          results[[key]] <- log2(y[,paste0(key,"_mutant")]/y[,paste0(key,"_control")])
        }
      }
      z <- do.call(cbind,results)
      stopifnot(all(is.finite(z)))
      groups[[arm]] <- z
      records[[paste(test,arm)]] <- data.frame(screen=role$screen,sex=role$sex,test,arm,omit="none",
             windows=calc$windows,dyads=sum(shared$site[include] %in% calc$ids),ess=calc$ess,mass=calc$mass,
             as.list(z[1, ]))
    }
    contributions[[test]][[i]] <- groups
  }
  assignments[[i]] <- bind_rows(records)
}
# 4. Compare groups first on all shared positions, then after the
# single-assay and joint restrictions. Preserve remaining control offsets.
summaries <- list()
for (test in tests) {
  results <- contributions[[test]]
  KR <- Reduce("+",lapply(results,"[[","KR"))/8
  Ac <- Reduce("+",lapply(results,"[[","Ac"))/8
  diff <- genomic_interval(KR-Ac)
  summaries[[test]] <- data.frame(test,measure=diff$measure,KR=KR[1, ],Ac=Ac[1, ],
                      estimate=diff$value,lo=diff$lo,hi=diff$hi,row.names=NULL)
}
estimates <- bind_rows(summaries)
print(filter(estimates,test %in% c("all","both")))
write_precise(bind_rows(assignments),file.path(audit,"coverage_assignments.tsv"))
write_precise(estimates,file.path(audit,"coverage_results.tsv"))
write_precise(bind_rows(selections),file.path(audit,"coverage_choices.tsv.gz"))
saveRDS(contributions,file.path(audit,"coverage_omissions.rds"))
cat("Saved depth-restricted contrasts in",audit,"\n")
