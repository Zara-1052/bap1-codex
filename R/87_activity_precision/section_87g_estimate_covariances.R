# 87_activity_precision/section_87g_estimate_covariances.R
# Does a cross-collection estimate separate ubiquitin and activity responses?
# Unit: conditional association with one DNA response, fitted to a
#       specified cohort in full, omitting an autosome or omitting a date.
# Inputs: 87a grid, 87b peak responses and the 87f covariance operations.
# Outputs: 87_activity_precision/tables/activity_{error.tsv.gz,moments.tsv.gz,
#          variances.tsv}, projection_checks.tsv, main_inputs.tsv,
#          main_grams.rds and main_members.rds
# Working directory: research/R
# Rscript 87_activity_precision/section_87g_estimate_covariances.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/partial_slopes.R")
grid <- read_activity("grid")
peaks <- read_activity("peaks")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Compare permitted dates for the primary analyses. Losing one of
# just two measurements leaves no replicate product, so skip that
# date omission. All 19 chromosome omissions are still required.
example <- peak_design(peaks,"peak")
print(droppable_dates(example))
print(droppable_dates(grid_design(grid,"grid")))
print(head(example$outcome))
print(table(peaks$sites$distal))

# 2. Keep the actual residual moments before evaluating any slope.
# Averaging over all products estimates the observed covariance.
# Restricting the products to separate dates estimates a repeatable
# signal under an assumption of independent measurement errors.
central_moments <- function(name,m) {
  obs <- m$models$observed
  distinct <- m$models[["repeat"]]
  variances <- data.frame(model=name,term=rownames(obs),observed=diag(obs),
           rep_value=diag(distinct),ratio=diag(distinct)/diag(obs),row.names=NULL)
  names(variances)[4] <- "repeat"
  estimates <- lapply(c("observed","repeat"),function(method) {
    values <- cbind(m$models[[method]],m$xy)
    sizes <- nrow(values)
    bind_rows(data.frame(model=name,method,a=rep(rownames(values),each=ncol(values)),
                    b=rep(colnames(values),sizes),moment=as.vector(t(values))),
              data.frame(model=name,method,a=colnames(m$xy),b=colnames(m$xy),
                         moment=m$variance_y,row.names=NULL))
  })
  list(variances=variances,moments=bind_rows(estimates))
}
estimate_model <- function(analysis) {
  projections <- residual_moments(analysis)
  pairs <- date_pairs(analysis$key,analysis$terms)
  measured <- assay_moments(projections$grams$all,pairs)
  checks <- verify_projection(analysis,projections$residual,pairs,measured)
  results <- central_moments(analysis$model,measured)
  records <- list()
  for (omit in names(projections$grams)) {
    moments <- assay_moments(projections$grams[[omit]],pairs)
    records[[omit]] <- coefficient_rows(analysis,moments,omit)
  }
  # When a collection is omitted the control projections remain
  # fixed and only the date weights and permitted products change.
  for (day in droppable_dates(analysis)) {
    remaining <- date_pairs(analysis$key,analysis$terms,day)
    moments <- assay_moments(projections$grams$all,remaining)
    records[[day]] <- coefficient_rows(analysis,moments,day)
  }
  cat(sprintf("%s  %d sites, %d date omissions\n",analysis$model,nrow(analysis$sites),
              length(droppable_dates(analysis))))
  c(results,list(estimates=bind_rows(records),checks=checks,inputs=record_matrices(analysis,"main"),
                 matrices=projections$grams,sites=analysis$sites))
}

# 3. The 12 regional specifications vary neighborhood, RNA and
# baseline adjustment. The six peak specifications vary age, site
# support and DNA batch. Inspect each control set in measurement_design.R.
labels <- c(region_cases,element_cases)
cases <- setNames(parallel::mclapply(labels,function(name) {
  analysis <- if (name %in% region_cases) grid_design(grid,name) else peak_design(peaks,name)
  estimate_model(analysis)
},mc.cores=workers,mc.preschedule=FALSE),labels)
bad <- which(!vapply(cases,is.list,TRUE))
if (length(bad)) stop(labels[bad[1]]," ",cases[[bad[1]]])
combine <- function(key) bind_rows(lapply(cases,"[[",key))
details <- combine("estimates")
variances <- combine("variances")
print(filter(variances,model=="grid"))
print(details %>% filter(omit=="all",method=="repeat") %>% distinct(model,target,valid) %>% count(model,valid))
write_precise(details,file.path(activity_tables,"activity_error.tsv.gz"))
write_precise(combine("moments"),file.path(activity_tables,"activity_moments.tsv.gz"))
write_precise(variances,file.path(activity_tables,"activity_variances.tsv"))
write_precise(combine("checks"),file.path(activity_tables,"projection_checks.tsv"))
write_precise(combine("inputs"),file.path(activity_tables,"main_inputs.tsv"))
saveRDS(lapply(cases,"[[","matrices"),file.path(activity_tables,"main_grams.rds"))
saveRDS(lapply(cases,"[[","sites"),file.path(activity_tables,"main_members.rds"))
cat(nrow(details),"fitted and incompatible entries saved in",activity_tables,"\n")
