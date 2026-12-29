# Rscript verification/external/check_56mn.R
source("56_direction/chemical_channels.R")
source("verification/external/direction_checks.R")
panel <- paired_panel()
sets <- readRDS(file.path(direction_tables,"channel_sites.rds"))
members <- list()
for (key in names(sets)) {
  h <- strsplit(key," ",fixed=TRUE)[[1]]
  d <- sets[[key]]
  for (screen in age_screens) for (group in channel_groups) {
    i <- which(panel_mask(panel,group,screen)[d$i])
    members[[length(members)+1L]] <- data.frame(support=h[1],class_name=h[2],group,
                  screen=as.integer(screen),n=length(i),sha=direction_hash(d$i[i]-1L,d$flip[i]))
  }
}
expected <- read_tsv(file.path(direction_checks,"channels/sites.tsv"))
tests <- list(compare_tables(do.call(rbind,members),expected,"channel positions",c(channel_keys,"screen")))
# Exact event, coverage and raw depth totals. The He reactions can give
# H > T. A chemical difference is computed without truncation. Allow
# 1e-7 on chromosome sums and 1e-9 on individual means and contrasts.
fields <- names(read_tsv(file.path(direction_tables,"channel_sums.tsv.gz")))
discrete <- grep("_depth_T_|_depth_H_|_T_zero_|_H_above_T_",fields,value=TRUE)
tests$sums <- direction_file("channel_sums","channels",c(channel_keys,"screen","chrom"),1e-7,0,c("n",discrete))
tests$result <- direction_file("channels","channels",c(channel_keys,"sample","form","position"),
                                  1e-9,0,c("n_min","n_max"),c("value","lo","hi"))
tests$age <- direction_file("channel_age_exchanges","channels",c(channel_keys,"as_older","form"),
                        1e-9,0,c("actual","n_min","n_max","max_difference","max_change"),c("difference","change"))
save_comparison(do.call(rbind,tests),"verification/external/56mn.tsv")
