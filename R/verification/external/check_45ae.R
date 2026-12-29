# Rscript verification/external/check_45ae.R
# Require exact agreement in all single-precision observations, support,
# site ordering and aliases. Only the double-precision arithmetic of
# linked regional measurements allows the bound from 45aa–ac.
source("verification/core/compare.R")
source("shared/formats.R")
source("45_acquisition/history_variables.R")
tables <- "45_acquisition/tables"
old <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition")
x <- readRDS(file.path(tables,"full_panel.rds"))
y <- read_parquet(file.path(old,"full_panel.parquet"))
regional <- c(regional_terms,"near_100_change","near_500_change")
ev <- list(all=compare_tables(x,y,"full",numeric_fields=regional,atol=1e-13))
for (name in c("common","region","atlas")) {
  a <- history_support(x,name)
  b <- history_support(y,name)
  ev[[name]] <- compare_tables(data.frame(known=a$known,valid=a$valid),data.frame(known=b$known,valid=b$valid),name)
}
save_comparison(do.call(rbind,ev),"verification/external/45ae.tsv")
