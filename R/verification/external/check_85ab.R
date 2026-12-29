# Rscript verification/external/check_85ab.R
# 45ae permits 1e-13 in the unmodeled regional controls and 59h
# uses double-precision log ratios with differences near 1e-15.
# The selection flag and all modeling columns must be exact. Weighted
# means allow 1e-10 for alternative summation of many sites.
source("verification/core/compare.R")
source("shared/retained_file.R")
source("85_window_prediction/window_inputs.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
dest <- "verification/external/iterations/85/review"
replay <- function(n) read_parquet(file.path(dest,paste0(n,".parquet")))
raw <- read_parquet(local_object(file.path(old,"context_input.parquet")))
input <- study_inputs()
stopifnot(!anyDuplicated(input$site),identical(names(raw),names(input)))
optional <- c("cov_log","adult_pc","adult_pc_d","P13_pc","P13_pc_d","Ub_size","Ub_level")
tests <- list()
tests$panel <- compare_tables(input,raw,"panel",NULL,optional,1e-13)
x <- read_tsv(file.path(window_tables,"context_frozen.tsv"))
id <- c("comparison","assignment","group","field")
tests$profiles <- compare_tables(x,replay("context_frozen"),"profiles",id,c("mass","value"),1e-10)
tests$printed <- compare_tables(x,file.path(old,"context_frozen.tsv"),"printed",id,c("mass","value"),1e-10)
tests$source <- compare_tables(replay("context_sources"),file.path(old,"context_sources.tsv"),"sources")
save_comparison(do.call(rbind,tests),"verification/external/85ab.tsv")
