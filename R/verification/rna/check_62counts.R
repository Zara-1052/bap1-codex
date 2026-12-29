# From research/R after replay_62_boundaries.py   Rscript verification/rna/check_62counts.R
source("verification/rna/mixture_tables.R")
folder <- Sys.getenv("DNA_COUNT_REPLAY","verification/rna/iterations/62_count_order")
checks <- list()
for (result in c("rescreen_count_assignments.tsv","rescreen_count_means.tsv")) {
  input <- if (grepl("means",result)) "rescreen.tsv" else "rescreen_assignments.tsv"
  expected <- read62(input,folder)
  observed <- read62(result)
  key <- if(input=="rescreen.tsv") "exclude" else names(observed)[1:4]
  for (fit in c(FALSE,TRUE)) {
    sel <- c(key,setdiff(names(expected)[grepl("^coef_",names(expected))==fit],key))
    checks[[length(checks)+1L]] <- compare_sheet(observed[sel],expected[sel],
      paste(input,if(fit) "fit" else "summary"),key,
      atol=if(fit) 1e-9 else 1e-12,rtol=if(fit) 1e-9 else 1e-12,signed=setdiff(sel,key))
  }
}
s <- read62("sampling_count_support.tsv")
support <- with(s,data.frame(sample,pair,screen,n=new_n))
checks[[5]] <- compare_sheet(support,read62("sampling_support.tsv",folder)[names(support)],
                             "new membership counts",names(support)[1:3])
adjusted <- read62("sampling_count_impact.tsv")
values <- with(adjusted,data.frame(sample,term,value=value_count,lo=lo_count,hi=hi_count))
checks[[6]] <- compare_sheet(values,read62("sampling.tsv",folder),"new CIs",c("sample","term"),
                             atol=1e-9,rtol=1e-9,signed=c("value","lo","hi"))
stopifnot(!any(adjusted$sign_change),!any(adjusted$interval_change))
p <- read62("sampling_count_draws.tsv")
stopifnot(!any(p$exact_target & !p$measured))
u <- read62("pool_balance_range.tsv")
computed <- read62("rescreen.tsv",folder)
primary <- read62("rescreen.tsv","../reviews/integrated")
v <- c(range(primary$diff_C_H),range(computed$diff_C_H))
stopifnot(all(sprintf("%.2f",v)==sprintf("%.2f",u$corrected)),
          sum(!is.na(u$written) & u$corrected!=u$written)==1L)
d <- read62("pool_plot.tsv")
checks[[7]] <- compare_sheet(d,rbind(data.frame(omit=primary$exclude,arm="KR",points=primary$KR_T),
                           data.frame(omit=primary$exclude,arm="Ac",points=primary$Ac_T)),
                           "pool plot",c("omit","arm"),signed="points",rtol=5.01e-11)
target <- read62("sampling.tsv","../reviews/integrated")
observed <- read62("chemical_plot.tsv")
checks[[8]] <- compare_sheet(observed[names(target)],
  subset(target,term=="M_minus_H" & sample %in% observed$sample),
  "slope plot",c("sample","term"),atol=1e-9,rtol=1e-9,signed=c("value","lo","hi"))
write_checks(do.call(rbind,checks),"verification/rna/62counts.tsv")
