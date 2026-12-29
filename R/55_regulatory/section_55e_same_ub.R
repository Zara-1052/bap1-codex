# 55_regulatory/section_55e_same_ub.R
# At similar H2AK119ub increases or within the same gene, do the DNA changes still differ?
# Unit: a KR or acetylation-loss window within the 55a normal gain screen.
# Inputs: 55a held-out controls, 45ae panel, 55d gene, bin and imaging assignments.
# Outputs: 55_regulatory/tables/geography*.tsv*, upward_ub_weights.tsv.gz and omission arrays.
# Working directory: research/R
# Rscript 55_regulatory/section_55e_same_ub.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/local_matches.R")
tables <- Sys.getenv("BAP1_GEO_TABLES","55_regulatory/tables")
predictions <- "55_regulatory/tables"
region <- readRDS(file.path(tables,"neighborhoods.rds"))
spatial <- grep("^R[012]_",names(region),value=TRUE)
assignments <- data.frame(sex_folds,direction="gain")
scopes <- c("peaks","rise","high","same_gene","same_200kb","imaging")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- dna_pools()
windows <- regulatory_grid()

# 1. Does a gain peak guarantee a positive signal change at its center?
# Compare the peak-only set to windows also rising by at least 0.10
# on the local log2(1 + signal) scale. Retain the negated loss call.
first <- normal_panel(windows,assignments[1, ],pools,predictions)
tested <- join_neighborhoods(first,region)
peaks <- filter(tested,ub_gain,!ub_loss)
print(peaks %>% group_by(case) %>% summarise(n=n(),not_higher=sum(ub_d<=0),
                          median_change=median(ub_d),rise=sum(ub_d>=.10)))
ub_model <- local_models("rise",spatial)$Ub
demo <- local_fit(tested,assignments[1, ],"rise","Ub",ub_model,spatial)
print(select(demo$records,arm,retained,n_T_lower5,n_T_higher5,ub_c,ub_d,total_adult))
print(head(demo$profiles))

# 2. Compare stricter signal thresholds, common locations and additional
# measurements in the normal granule reference. A very small effective
# size limits interpretation even with close agreement of weighted means.
compare_locations <- function(i) {
  meta <- assignments[i, ]
  t <- normal_panel(windows,meta,pools,predictions)
  z <- join_neighborhoods(t,region)
  historical <- single <- list()
  for (scope in scopes) {
    models <- local_models(scope,spatial)
    for (model in names(models)) {
      terms <- models[[model]]
      key <- paste(scope,model)
      historical[[key]] <- local_fit(z,meta,scope,model,terms,spatial)
      if (anyDuplicated(terms)) {
        stopifnot(identical(terms[duplicated(terms)],"ub12_c"))
        single[[key]] <- local_fit(z,meta,scope,model,unique(terms),spatial)
      }
    }
  }
  cat(i,length(historical),"comparisons and",length(single),"single-copy checks\n")
  list(historical=historical,single=single)
}
parts <- parallel::mclapply(seq_len(nrow(assignments)),compare_locations,
                             mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])

# 3. Distinguish the observed unweighted counts from the weighted
# fractions. The interval retains each fit when omitting a chromosome.
for (version in c("historical","single")) {
  fits <- unlist(lapply(parts,"[[",version),recursive=FALSE,use.names=FALSE)
  collect <- function(key) bind_rows(lapply(fits,"[[",key))
  diagnostics <- collect("support")
  records <- collect("records")
  values <- unlist(lapply(fits,"[[","values"),recursive=FALSE,use.names=FALSE)
  keys <- records[1:7]
  estimates <- average_assignments(keys,values,c("scope","model","arm"))
  problems <- collect("problems")
  if (!nrow(problems)) problems <- data.frame(assignments[0, ],scope=character(),
                                             model=character(),error=character())
  print(count(diagnostics,scope,status))
  print(estimates %>% filter(arm=="difference",endpoint=="total_adult") %>%
          select(scope,model,value,lo,hi))
  prefix <- file.path(tables,if (version=="historical") "geography" else "geography_single")
  write_precise(diagnostics,paste0(prefix,"_support.tsv.gz"))
  write_precise(records,paste0(prefix,"_screens.tsv.gz"))
  write_precise(problems,paste0(prefix,"_problems.tsv"))
  saveRDS(list(keys=keys,values=values),paste0(prefix,"_omissions.rds"))
  write_precise(estimates,paste0(prefix,".tsv.gz"))
  if (version=="historical") write_precise(collect("profiles"),file.path(tables,"upward_ub_weights.tsv.gz"))
  cat(prefix,nrow(estimates),"estimates\n")
}
