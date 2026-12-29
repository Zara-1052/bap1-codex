# 72_tet_changes/section_72b_pool_intervals.R
# How consistent are the same Bap1 contrasts among the observed pools?
# Unit: an early or adult laboratory DNA pool at a fixed set of anchors.
# Inputs: 71d pool order, 71e library profiles, 72a original panel membership.
# Outputs: 72_tet_changes/tables/{paired_libraries,library_comparison}.tsv.gz,
# pool_designs.tsv and historical/early_pairing.tsv.gz
# Working directory: research/R
# Rscript 72_tet_changes/section_72b_pool_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/region_groups.R")
source("shared/precision.R")
history <- "72_tet_changes/historical"
dir.create(history,showWarnings=FALSE)
elements <- pc_elements()
groups <- readRDS(file.path(tet_tables,"element_groups.rds"))
pools <- pc_libraries()
profiles <- paired_regions("libraries",elements)
eligible <- profiles$core$n>0 & profiles$flank$n>0
fields <- as.vector(rbind(paste0("lib",0:15,"_m"),paste0("lib",0:15,"_h")))
data.table::setDTthreads(1L)

# 1. First subtract flank from center separately for each pool
# and modification. Keep only measurement columns. The initial
# historical subtraction included the string-valued window label.
center <- as.matrix(profiles$core[fields])
flank <- as.matrix(profiles$flank[fields])
contrast <- center-flank
adult <- filter(pools,stage=="adult")
early <- filter(pools,stage=="P12")
stopifnot(all(adult$sex[1:4]==adult$sex[5:8]),all(adult$batch[1:4]==adult$batch[5:8]))
adult$pair <- rep(1:4,2L)
early$pair <- NA_integer_
design <- model.matrix(~ mutant + male,
        data.frame(mutant=as.numeric(early$condition=="mutant"),male=as.numeric(early$sex=="male")))
print(cbind(early,design))
write_precise(bind_rows(data.frame(early,design,check.names=FALSE),adult),file.path(tet_tables,"pool_designs.tsv"))

# 2. Inspect one 5hmCG response. Average over all eligible late
# anchors within a pool before estimating variation across pools.
i <- eligible & groups$pc_late
observations <- colMeans(contrast[i,paste0("lib",0:15,"_h")])
print(data.frame(pools,center_minus_flank=unname(observations)))
change <- observations[13:16]-observations[9:12]
print(c(adult_mean=mean(change),paired_se=sd(change)/sqrt(4)))

# 3. In adult data the pair is defined by sex and batch. At P12
# two replicates per sex and genotype do not imply matched donors.
# Use a sex-adjusted linear model with five residual degrees of freedom.
# Retain the superseded pairing only for the historical audit.
interval <- function(y,stage) {
  difference <- y[5:8]-y[1:4]
  estimate <- mean(difference)
  paired_half <- qt(.975,3)*sd(difference)/2
  half <- paired_half
  if (stage=="P12") {
    fit <- lm.fit(design,y)
    variance <- sum(fit$residuals^2)/fit$df.residual
    scale <- solve(crossprod(design))[2,2]
    stopifnot(abs(fit$coefficients[2]-estimate)<1e-10,abs(scale-.5)<1e-12,fit$df.residual==5L)
    half <- qt(.975,fit$df.residual)*sqrt(variance*scale)
  }
  data.frame(estimate,lo=estimate-half,hi=estimate+half,
             paired_lo=estimate-paired_half,paired_hi=estimate+paired_half)
}
print(interval(observations[1:8],"P12"))

# 4. The denominators are set by dyad coverage, not the magnitude
# of the response. Keep both age-specific sets of observed pool means.
rows <- list()
windows <- list(core=center,flank=flank,coreMinusFlank=contrast)
for (name in names(groups)) {
  selected <- groups[[name]] & eligible
  for (window in names(windows)) {
    means <- colMeans(windows[[window]][selected, ,drop=FALSE])
    m <- means[paste0("lib",0:15,"_m")]
    h <- means[paste0("lib",0:15,"_h")]
    assays <- list(m=m,h=h,s=m+h)
    for (mark in names(assays)) for (stage in c("P12","adult")) {
      idx <- which(pools$stage==stage)
      y <- unname(assays[[mark]][idx])
      observed <- as.list(setNames(y,paste0("lib",pools$library[idx])))
      rows[[paste(name,window,mark,stage)]] <- data.frame(group=name,window,key=mark,
              stage,n=sum(selected),interval(y,stage),observed)
    }
  }
}
all <- bind_rows(rows)
current <- select(all,-paired_lo,-paired_hi)
earlier <- all %>% mutate(lo=paired_lo,hi=paired_hi) %>% select(-paired_lo,-paired_hi)
effect <- all %>% filter(stage=="P12") %>%
  transmute(group,window,key,stage,n,estimate,lo,hi,paired_lo,paired_hi,
       fixed_width=hi-lo,old_width=paired_hi-paired_lo,
       old_excludes=paired_lo>0 | paired_hi<0,new_excludes=lo>0 | hi<0)
print(table(previous=effect$old_excludes,adjusted=effect$new_excludes))
print(current %>% filter(group=="pc_late",window=="coreMinusFlank",key=="h"))
write_precise(current,file.path(tet_tables,"paired_libraries.tsv.gz"))
write_precise(earlier,file.path(history,"early_pairing.tsv.gz"))
write_precise(effect,file.path(tet_tables,"library_comparison.tsv.gz"))
cat(nrow(current),"age and panel estimates in",tet_tables,"\n")
