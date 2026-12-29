# 89_kinetics/section_89f_sensitivity.R
# Does the improved 5hmCG prediction survive alternative windows and assays?
# Unit is a mean trajectory, recomputed within each omitted chromosome set.
# Inputs from 89b and c are endpoints, assay states and support.
# Outputs in 89_kinetics/tables are comparison, omissions and by_group TSVs.
# Working directory is research/R
# Rscript 89_kinetics/section_89f_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/compare_composition.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "89_kinetics/tables"
states <- data.table::fread(file.path(tables,"states.tsv.gz"),data.table=FALSE,
                            colClasses=c(sex="character"))
support <- read.delim(file.path(tables,"support.tsv"))
endpoints <- read.delim(file.path(tables,"endpoints.tsv"))
report <- c("progress_linear","progress","h_obs","h_pred","h_error","h_resid_linear","h_resid_share",
            "total_normal","total_mutant","h_normal","h_mutant","h_control","m_control","m_obs",
            "at74_sum_err","at74_h_err","at100_sum_err")
data.table::setDTthreads(1L)

# 1. Does a control trajectory fitted to the means reach the mutant total?
# Look first at the ATAC loss peaks, regardless of normal age change.
metadata <- endpoints %>% distinct(direction,path,selection,n_min,n_max)
inputs <- states %>% left_join(metadata,by=c("direction","selection"),relationship="many-to-one")
stopifnot(!anyNA(inputs$path))
averages <- inputs %>%
  group_by(direction,path,selection,n_min,n_max,version,omit,stage) %>%
  summarise(across(c(U,M,H),mean),pools=n(),.groups="drop")
stopifnot(all(averages$pools==8))
atac <- filter(averages,selection=="atac_loss",version=="raw",omit=="full")
observed <- endpoint_matrix(atac)
print(observed)
print(compare_paths(observed,atac$path[1])[c("status","total_normal","total_mutant","at74_sum_err")])

# 2. Refit each trajectory to its control endpoints. The same function
# returns the share interpolation, direct linear comparison, two-step
# prediction, fixed-time checks and the adult decomposition from 89d.
estimates <- function(x,keys,verify=FALSE) {
  groups <- split(seq_len(nrow(x)),interaction(x[keys],drop=TRUE,lex.order=TRUE))
  rows <- lapply(groups,function(i) {
    observations <- endpoint_matrix(x[i, ])
    estimate <- compare_paths(observations,x$path[i[1]],integrate=verify)
    c(as.list(x[i[1],keys]),estimate)
  })
  bind_rows(rows)
}
model_keys <- c("direction","path","selection","n_min","n_max","version")
full <- filter(averages,omit=="full")
models <- estimates(full,model_keys,verify=TRUE)
print(count(models,direction,version,status))
print(models %>% filter(direction=="loss",selection=="at_least_20") %>%
        select(version,h_obs,h_pred,h_error,h_resid_linear,h_resid_share,progress))

# 3. Remove the same chromosome from each pool. The variability is across
# genomic contributions with these animals fixed. Only raw estimates had
# omission intervals. An infeasible omission leaves the interval blank.
subsets <- filter(averages,omit!="full",version=="raw") %>% rename(chrom=omit)
omitted <- estimates(subsets,c(setdiff(model_keys,"version"),"chrom"))
intervals <- function(x) {
  if (!setequal(x$chrom,autosomes)) stop("A chromosome omission is missing")
  full <- filter(models,version=="raw",direction==x$direction[1],selection==x$selection[1])
  stopifnot(nrow(full)==1)
  statistics <- bind_rows(select(full,all_of(report)),select(x,all_of(report)))
  usable <- vapply(statistics,function(v) all(is.finite(v)),TRUE)
  limits <- genomic_interval(statistics[usable])
  bounds <- c(setNames(limits$lo,paste0(limits$measure,"_lo")),
              setNames(limits$hi,paste0(limits$measure,"_hi")))
  c(as.list(full[model_keys]),as.list(bounds))
}
limits <- bind_rows(lapply(split(omitted,interaction(omitted$direction,omitted$selection,drop=TRUE)),
                           intervals))
failed <- support %>% filter(!status %in% c("eligible","absent in all assignments")) %>%
  select(direction,selection,status)
results <- left_join(models,limits,by=model_keys,relationship="one-to-one") %>%
  bind_rows(failed)
print(results %>% filter(version=="raw",selection %in% c("at_least_20","ac_up","ac_down")) %>%
        select(direction,selection,h_error,h_error_lo,h_error_hi,progress,within,at74_sum_err))

# 4. Refit separately for each assignment and sex. Also average the two
# sexes within one assignment before fitting. Repeated use of a library
# in different assignments precludes counting the rows as independent.
primary <- states %>% filter(version!="raw") %>% distinct(direction,selection)
single <- inputs %>% filter(omit=="full") %>%
  semi_join(primary,by=c("direction","selection"))
both <- single %>%
  group_by(across(all_of(c(model_keys,"early","late","stage")))) %>%
  summarise(across(c(U,M,H),mean),sex="both",.groups="drop")
parts <- bind_rows(single,both)
partial <- estimates(parts,c(model_keys,"early","late","sex"))
print(count(partial,sex,status))
write_precise(results,file.path(tables,"comparison.tsv.gz"))
write_precise(omitted,file.path(tables,"omissions.tsv.gz"))
write_precise(partial,file.path(tables,"by_group.tsv.gz"))
cat(nrow(results),"models,",nrow(omitted),"omissions,",nrow(partial),"split estimates in",tables,"\n")
