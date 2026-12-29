# 55_regulatory/section_55b2_export_weights.R
# Can rounding in a saved window weight matter after selecting shared CpGs?
# Unit: a positive-weight window in the six exported matching specifications.
# Inputs: 55a2 arithmetic-order predictions, 45ae measurements and 55d locations.
# Outputs: 55_regulatory/ordered/{gain_quadratic_main_weights.rds,upward_ub_weights.tsv.gz}
# Working directory: research/R
# Rscript 55_regulatory/section_55b2_export_weights.R

source("55_regulatory/local_matches.R")
source("55_regulatory/ordered_overlap.R")
ordered <- Sys.getenv("BAP1_ORDER_OUTPUT","55_regulatory/ordered")
windows <- regulatory_grid()
pools <- dna_pools()
region <- readRDS("55_regulatory/tables/neighborhoods.rds")
assignments <- data.frame(sex_folds,direction="gain")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The first five fits are the exported members of the matching
# analysis. The last requires both a gain peak and a local rise. Its
# eleven-digit text boundary is the one used in the later mixture audit.
export_weights <- function(i) {
  meta <- assignments[i, ]
  t <- normal_panel(windows,meta,pools,ordered)
  arms <- chromatin_arms(t,"KR_vs_Ac")
  main <- list()
  for (mode in c("core","common")) {
    eligible <- available_windows(t,mode)
    use <- eligible$eligible & (arms$case | arms$other)
    x <- t[use, ]
    case <- arms$case[use]
    methods <- balancing_models(mode,arms$omit)
    for (model in intersect(names(methods),c("calibrated","normal","full","fine"))) {
      rule <- if (model=="fine") "fine" else "normal"
      cell <- profile_bins(x,rule)
      w <- ordered_overlap(x[methods[[model]]],case,cell)
      mass <- colSums(w)
      keep <- mass>0
      main[[paste(mode,model)]] <- data.frame(meta,mode,contrast="KR_vs_Ac",model,site=x$site[keep],
                   case=case[keep],weight=mass[keep],cell=cell[keep],row.names=NULL)
    }
  }
  # 2. Index the strata before restricting to the Ub subset, as in 55e.
  candidates <- join_neighborhoods(t,region)
  bin <- profile_bins(candidates)
  eligible <- with(candidates,ub_gain & !ub_loss & ub_d>=.10)
  terms <- local_models("rise",character())$Ub
  stopifnot(all(is.finite(as.matrix(candidates[eligible,union(terms,local_metrics)]))))
  x <- candidates[eligible, ]
  w <- ordered_overlap(x[terms],x$case,bin[eligible])
  ub <- lapply(1:2,function(j) {
    keep <- which(w[j, ]>0)
    data.frame(meta,scope="rise",model="Ub",arm=c("other","case")[j],site=x$site[keep],
         weight=w[j,keep],chrom=x$chrom[keep],start=x$start[keep],ub_d=x$ub_d[keep],ub_c=x$ub_c[keep],
         T=x$total_adult[keep],H=x$hmc_adult[keep],M=x$mc_adult[keep],row.names=NULL)
  })
  cat(i,length(main),"main models and",sum(w>0),"Ub windows\n")
  list(main=dplyr::bind_rows(main),ub=dplyr::bind_rows(ub))
}
parts <- parallel::mclapply(seq_len(nrow(assignments)),export_weights,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
main <- dplyr::bind_rows(lapply(parts,"[[","main"))
ub <- dplyr::bind_rows(lapply(parts,"[[","ub"))
saveRDS(main,file.path(ordered,"gain_quadratic_main_weights.rds"))
saveRDS(ub,file.path(ordered,"upward_ub_weights.rds"))
write_precise(ub,file.path(ordered,"upward_ub_weights.tsv.gz"),11)
cat("Saved",nrow(main)+nrow(ub),"weighted observations in",ordered,"\n")
