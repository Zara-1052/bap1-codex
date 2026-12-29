# 55_regulatory/section_55e2_repeated_term.R
# Did repeating the P12 control signal in one part of the balance change the result?
# Unit: an estimate or an assignment from the two fits to the same eligible windows.
# Inputs: 55e recorded and single-copy fits.
# Outputs: 55_regulatory/tables/repeated_term_{effects,support,assignments}.tsv.gz
# Working directory: research/R
# Rscript 55_regulatory/section_55e2_repeated_term.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- Sys.getenv("BAP1_GEO_TABLES","55_regulatory/tables")
load_fit <- function(suffix) data.table::fread(file.path(tables,paste0("geography",suffix,".tsv.gz")),
               data.table=FALSE,check.names=FALSE,na.strings="NA",nThread=1L)
paired <- function(suffix,fields) {
  first <- load_fit(suffix)
  once <- load_fit(paste0("_single",suffix))
  result <- inner_join(first,once,by=fields,relationship="one-to-one",suffix=c("_recorded","_once"))
  stopifnot(nrow(result)==nrow(once))
  result
}

# 1. The P12 control term was included both with the Ub variables
# and again with the other control measurements. Two identical columns
# halve its effective slope penalty under equal ridge penalties.
id <- c("early","adult","test_sex","direction","scope","model")
support <- paired("_support",id)
support <- support %>% mutate(change_case=ess_case_once-ess_case_recorded,
         change_other=ess_control_once-ess_control_recorded,status_changed=status_recorded!=status_once)
stopifnot(with(support,all(n_case_recorded==n_case_once & n_control_recorded==n_control_once &
                   strata_recorded==strata_once & initial_mass_recorded==initial_mass_once)))
print(count(support,scope,status_recorded,status_once))
assignments <- paired("_screens",c(id,"arm"))
assignments$change <- assignments$total_adult_once-assignments$total_adult_recorded
print(head(arrange(assignments,desc(abs(change))) %>% select(all_of(id),arm,change)))

# 2. Report all endpoints and interval movements, including changes
# confined to a numerically tiny remaining imbalance of a fitted term.
effects <- paired("",c("scope","model","arm","endpoint")) %>%
  mutate(change=value_once-value_recorded,low_change=lo_once-lo_recorded,
         high_change=hi_once-hi_recorded,sign_change=sign(value_once)!=sign(value_recorded),
         interval_change=(lo_once>0)!=(lo_recorded>0) | (hi_once<0)!=(hi_recorded<0))
print(effects %>% filter(arm=="difference",endpoint=="total_adult") %>%
      select(scope,model,value_recorded,value_once,change,interval_change))
for (name in c("support","assignments","effects")) {
  path <- file.path(tables,paste0("repeated_term_",name,".tsv.gz"))
  write_precise(get(name),path)
  cat("Saved",path,"\n")
}
