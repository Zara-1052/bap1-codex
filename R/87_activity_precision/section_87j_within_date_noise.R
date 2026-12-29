# 87_activity_precision/section_87j_within_date_noise.R
# Does the regional model become possible if ATAC noise is estimated within dates?
# Unit: collection and genotype-specific deviations for each ATAC position.
# Inputs: 87a, b and i measurements and the date-covariance calculations.
# Outputs: 87_activity_precision/tables/activity_{bands.tsv.gz,atac.tsv,
#          failure.tsv,path.tsv}, bands_{inputs.tsv,grams.rds,members.rds}
# Working directory: research/R
# Rscript 87_activity_precision/section_87j_within_date_noise.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/alternative_noise.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
grid <- read_activity("grid")
peaks <- read_activity("peaks")
grid$variation <- read_activity("atac_grid")
bands <- read_activity("atac_peaks")
peaks$variation <- bands$variation
peaks$blocks <- bands$blocks

# 1. At one peak we can compare the declaration of a whole-peak
# predictor with the locations of the DNA, then add the corresponding
# local accessibility and acetylation changes together.
print(positions)
example <- atac_design(peaks,"local")
print(example$terms)
print(head(example$outcome[,1:6]))

# 2. In a two-date assay, observed minus repeat variance of the mean
# equals one quarter of mean squared disagreement between dates.
# Independently estimate within-date variance from library scatter.
fit_noise <- function(name) {
  panel <- if (name %in% atac_regions) grid else peaks
  a <- atac_design(panel,name)
  op <- date_pairs(a$key,a$terms)
  projected <- residual_moments(a)
  central <- alternative_moments(projected$grams$all,a,op)
  o <- c(a$atac,paste0(a$atac,"_L"))
  obs <- central$models$measured
  separate <- central$models[["repeat"]]
  day <- central$models$ATAC_dates
  i <- which(a$key$label==o[1])
  stopifnot(length(i)==2L)
  disagreement <- mean((projected$residual[,i[1]]-projected$residual[,i[2]])^2)/4
  stopifnot(abs(disagreement-(obs[o[1],o[1]]-separate[o[1],o[1]]))<1e-10)
  variance <- data.frame(model=name,term=o,observed=diag(obs)[o],other=diag(separate)[o],
      within_date_noise=diag(central$noise),date_signal=diag(day)[o],
      additional=diag(day)[o]-diag(separate)[o],row.names=NULL)
  names(variance)[4] <- "repeat"
  diagnostic <- bind_rows(diagnose_covariance(name,"observed",obs),
         diagnose_covariance(name,"repeat",separate),diagnose_covariance(name,"ATAC_dates",day))
  path <- interpolate_activity(a,central)

  # 3. The appended columns are used for the noise estimate only.
  # Exclude them from the outcomes and refit with each chromosome left out.
  outcomes <- a
  outcomes$outcome <- a$outcome[,seq_len(a$n_dna),drop=FALSE]
  estimates <- lapply(names(projected$grams),function(omit) {
    scores <- alternative_moments(projected$grams[[omit]],a,op)
    coefficient_rows(outcomes,scores,omit)
  })
  cat(sprintf("%s  %d observations, %d ATAC positions\n",name,nrow(a$sites),length(a$atac)))
  list(variance=variance,diagnostic=diagnostic,path=path,estimates=bind_rows(estimates),
     inputs=record_matrices(a,"bands"),matrices=projected$grams,sites=a$sites)
}
jobs <- c(atac_regions,atac_peaks)
results <- setNames(parallel::mclapply(jobs,fit_noise,mc.cores=workers,mc.preschedule=FALSE),jobs)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(jobs[bad[1]]," ",results[[bad[1]]])
combine <- function(tag) bind_rows(lapply(results,"[[",tag))
records <- combine("estimates")
variance <- combine("variance")
diagnostics <- combine("diagnostic")
print(filter(variance,model %in% c("grid","peak")))
print(filter(diagnostics,model=="grid",method=="repeat"))
write_precise(records,file.path(activity_tables,"activity_bands.tsv.gz"))
write_precise(variance,file.path(activity_tables,"activity_atac.tsv"))
write_precise(diagnostics,file.path(activity_tables,"activity_failure.tsv"))
write_precise(combine("path"),file.path(activity_tables,"activity_path.tsv"))
write_precise(combine("inputs"),file.path(activity_tables,"bands_inputs.tsv"))
saveRDS(lapply(results,"[[","matrices"),file.path(activity_tables,"bands_grams.rds"))
saveRDS(lapply(results,"[[","sites"),file.path(activity_tables,"bands_members.rds"))
cat(nrow(records),"band estimates and",nrow(diagnostics),"diagnostics in",activity_tables,"\n")
