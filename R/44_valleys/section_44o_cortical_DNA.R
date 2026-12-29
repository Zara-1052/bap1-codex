# 44_valleys/section_44o_cortical_DNA.R
# Do the cerebellar sites also respond to cortical Dnmt3a perturbations?
# Unit: a summit on common CpGs in the lab and independent cortical samples.
# Inputs: 44e common-grid DNA, 44g states, 46k summit labels.
# Outputs: 44_valleys/tables/external_{P39,P39Gu,both,bothGu}.tsv.gz and external_support.tsv
# Working directory: research/R
# Rscript 44_valleys/section_44o_cortical_DNA.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/cortical_comparisons.R")
source("shared/precision.R")
source("shared/age_effects.R")
tables <- "44_valleys/tables"
sites <- readRDS("46_ring_dna/tables/properties.rds")
assignments <- readRDS(file.path(tables,"fate_assignments.rds"))
halves <- expand.grid(late=1:2,early=1:2)
sets <- lapply(1:4,function(j) cortical_populations(sites,assignments,halves$early[j],halves$late[j]))
methods <- c("P39","P39Gu","both","bothGu")
pools <- dna_pools()
li_late <- paste0("GSM",6346236:6346239)
li_birth <- paste0("GSM",5050891:5050898)
gu <- paste0("GSM",5683981:5683988)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Use the held-out Ferguson pools. Keep all four cortical mutant
# versus control pairs visible as diagnostics alongside the average.
cortical_dna <- function(x,early,late) {
  p12 <- c(3L-early,5L-early)
  adult <- c(11L-late,13L-late)
  first <- rowMeans(x[,p12])
  last <- rowMeans(x[,adult])
  effect <- rowMeans(x[,adult+4L])-last
  measures <- list(lab12=first,lab_adult=last,lab_normal=last-first,lab_effect=effect,
    lab_interaction=effect-(rowMeans(x[,p12+4L])-first))
  wt <- rowMeans(x[,li_late[1:2]])
  ko <- rowMeans(x[,li_late[3:4]])
  measures$Li_WT <- wt
  measures$Li_cKO <- ko
  measures$Li_delta <- ko-wt
  for (i in 0:1) for (j in 0:1)
    measures[[paste0("Li_pair",i,j)]] <- x[,li_late[i+3L]]-x[,li_late[j+1L]]
  if (all(li_birth %in% colnames(x))) {
    birth <- rowMeans(x[,li_birth[1:6]])
    mutant <- rowMeans(x[,li_birth[7:8]])
    measures <- c(measures,list(Li_P0_WT=birth,Li_P0_KO=mutant,Li_P0=mutant-birth,
                   Li_normal=wt-birth,Li_mut_age=ko-mutant,Li_interaction=(ko-wt)-(mutant-birth)))
  }
  if (all(gu %in% colnames(x))) {
    measures$Gu_WT <- rowMeans(x[,gu[1:2]])
    for (k in 1:3) {
      label <- paste0("Gu_",c("a1","a2","dN")[k])
      ids <- gu[2L*k+1:2]
      measures[[label]] <- rowMeans(x[,ids])-measures$Gu_WT
      for (i in 0:1) for (j in 0:1)
        measures[[paste0(label,"_",i,j)]] <- x[,ids[i+1L]]-x[,gu[j+1L]]
    }
    measures$Gu_dN_minus_a2 <- rowMeans(x[,gu[7:8]])-rowMeans(x[,gu[5:6]])
    measures$Gu_a1_minus_a2 <- rowMeans(x[,gu[3:4]])-rowMeans(x[,gu[5:6]])
    measures$Gu_a1_minus_dN <- rowMeans(x[,gu[3:4]])-rowMeans(x[,gu[7:8]])
  }
  as.data.frame(measures)
}

# 2. Restriction to more samples changes both the denominator and the
# set of CpGs contributing to a site. Repeat each coverage panel in full.
compare_tissue <- function(label) {
  grid <- readRDS(file.path(tables,paste0(label,"_joint.rds")))
  expected <- c(pools$sample_id,li_late,if (startsWith(label,"both")) li_birth,if (endsWith(label,"Gu")) gu)
  stopifnot(all(grid$rows==sites$row),all(grid$centers==sites$center),identical(grid$samples,expected))
  estimates <- eligibility <- list()
  for (window in c("core","near","flank")) {
    observed <- grid$observations[,window, ]
    ok <- grid$n[,window]>0L
    stopifnot(all(ok==complete.cases(observed)))
    results <- lapply(1:4,function(j) {
      y <- cortical_dna(observed,halves$early[j],halves$late[j])
      split_contrasts(y,ok,sites$chrom,sets[[j]])
    })
    estimates[[window]] <- summarize_cortical(results,label,window)
    eligibility[[window]] <- cortical_support(results,label,window)
  }
  table <- bind_rows(estimates)
  print(filter(table,panel=="ring",group=="R_gain",category=="group",state=="early_only",
            window=="core",measure %in% c("lab_effect","Li_delta","Li_P0","Gu_a1","Gu_a2","Gu_dN")) %>%
          select(support,n_min,n_max,measure,value,lo,hi))
  write_precise(table,file.path(tables,paste0("external_",label,".tsv.gz")))
  bind_rows(eligibility)
}
populations <- parallel::mclapply(methods,compare_tissue,mc.cores=workers)
bad <- which(!vapply(populations,is.data.frame,TRUE))
if (length(bad)) stop(methods[bad[1]]," ",populations[[bad[1]]])
write_precise(bind_rows(populations),file.path(tables,"external_support.tsv"))
cat("Cortical genotype effects and group counts saved in",tables,"\n")
