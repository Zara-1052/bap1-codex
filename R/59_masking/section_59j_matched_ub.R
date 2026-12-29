# 59_masking/section_59j_matched_ub.R
# Does the DNA contrast survive selection and matching on H2AK119ub reads?
# Unit: one 500 bp DNA window in one of eight assignments of control pools.
# Inputs: 45ae measurements, 55a2 predicted controls, 55b2 weights, 59i signals.
# Outputs: 59_masking/tables/rematch_{ub_6,ub_3}_{support,assignments,estimates}.tsv.gz
# and per-site windows, eligibility and chromosome omissions in RDS files.
# Working directory: research/R
# Rscript 59_masking/section_59j_matched_ub.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/rematching.R")
data.table::setDTthreads(1L)
studies <- c("ub_6","ub_3")
predictions <- "55_regulatory/ordered"
pools <- dna_pools()
grid <- regulatory_grid()
assignments <- data.frame(sex_folds,direction="gain")
earlier <- readRDS(file.path(predictions,"upward_ub_weights.rds"))

# 1. Before adjustment inspect the two exclusive groups. A KR site
# has gains in H3K4me3 and RING1B. An Ac site loses H3K27ac.
# Neither the dual responses nor the other sites enter this comparison.
first <- assignments[1, ]
t <- normal_panel(grid,first,pools,predictions)
print(with(t,table(KR=flag_both,Ac=flag_ac_loss)))
raw <- raw_profiles("ub_6")
candidates <- response_groups(t,raw)
screens <- raw_comparisons(candidates,"ub_6")
read_only <- candidates[screens$read_only$use, ]
print(with(candidates,table(KR=case,passes=lab_hit)))
print(head(select(read_only,site,chrom,start,case,lab_count,lab_logc,lab_logFC,total_adult)))

# 2. Do both arms have counterparts in the same normal DNA strata?
# A site can pass the filter yet receive no weight. For each supported
# cell, a weighted logistic fit further balances the continuous terms.
test <- match_exposure(candidates,first,"ub_6","read_only",screens$read_only)
print(test$terms)
print(test$support)
print(with(test$eligible,table(KR=case,retained=weight>0)))
print(select(test$summary,arm,n,n_T_lower5,n_T_higher5,lab_logFC,lab_p50,total_adult))
print(head(filter(test$eligible,weight==0)))

# 3. Compare the seven six-pair screens with the five screens requiring
# the same three pairs on both maps. The remaining collection in each
# split is held out only for chromatin, with the same DNA assay reused.
rematch_assignment <- function(meta,study,raw) {
  t <- normal_panel(grid,meta,pools,predictions)
  q <- response_groups(t,raw)
  settings <- raw_comparisons(q,study)
  result <- lapply(names(settings),function(s)
    match_exposure(q,meta,study,s,settings[[s]]))
  old <- earlier[earlier$early==meta$early & earlier$adult==meta$adult &
                 earlier$test_sex==meta$test_sex, ]
  a <- result[[1]]$eligible
  selected <- a[a$weight>0, ]
  k <- match(selected$site,old$site)
  stopifnot(!anyNA(k),length(k)==nrow(old),all(selected$case==(old$arm[k]=="case")),
            max(abs(selected$weight-old$weight[k]))<1e-10)
  cat(study,meta$early,meta$adult,meta$test_sex,nrow(q),"candidates,",length(result),"fits\n")
  result
}

# 4. Average the eight estimates within each omission. The genomic
# interval describes variability over autosomes for these fixed weights
# and samples. The eight assignments overlap in loci and animals.
for (study in studies) {
  raw <- raw_profiles(study)
  parts <- lapply(seq_len(nrow(assignments)),function(i)
                    rematch_assignment(assignments[i, ],study,raw))
  fits <- unlist(parts,recursive=FALSE,use.names=FALSE)
  combine <- function(field) bind_rows(lapply(fits,"[[",field))
  support <- combine("support")
  records <- combine("summary")
  sites <- combine("sites")
  eligible <- combine("eligible")
  keys <- records[c("early","adult","test_sex","direction","scenario","arm")]
  values <- unlist(lapply(fits,"[[","effects"),recursive=FALSE,use.names=FALSE)
  estimates <- average_assignments(keys,values,c("scenario","arm")) %>%
    rename(term=endpoint,min_assignment=smallest,max_assignment=largest)
  stopifnot(!anyDuplicated(sites[c("early","adult","test_sex","scenario","site")]),
            nrow(support)==8*length(unique(support$scenario)))
  print(count(support,scenario,status))
  print(estimates %>% filter(arm=="difference",term=="total_adult") %>%
             select(scenario,value,lo,hi))
  prefix <- file.path(mask_tables,paste0("rematch_",study,"_"))
  write_precise(support,paste0(prefix,"support.tsv.gz"))
  write_precise(records,paste0(prefix,"assignments.tsv.gz"))
  write_precise(estimates,paste0(prefix,"estimates.tsv.gz"))
  saveRDS(list(eligible=eligible,terms=lapply(fits,"[[","terms")),paste0(prefix,"eligibility.rds"))
  saveRDS(list(keys=keys,values=values),paste0(prefix,"omissions.rds"))
  saveRDS(sites,paste0(prefix,"windows.rds"))
  cat(nrow(sites),"positive-weight window assignments saved under",prefix,"\n")
}
