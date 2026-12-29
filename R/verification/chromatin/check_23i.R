# Rscript verification/chromatin/check_23i.R from research/R
# The summary was printed to three decimal places after recomputing
# from intermediate values printed to five significant digits. Compare
# all repeated rows with an occurrence key. Notes were rewritten.
source("verification/chromatin/compare_tables.R")
file <- "23_active_domains/tables/historical/summary_from_printed.tsv"
z <- fread("../reviews/opus_audit/me3_matching/results/summary.tsv")
z[,occurrence:=seq_len(.N),by=spec]
comparison <- fread(file)
compare_tables("23i_summary",comparison[,!"note"],z[,!"note"],c("spec","occurrence"),
               c(paste0("pair",1:4),"mean"),atol=.000500001)
# Compare the point estimates used in the historical panels back to the
# source fits, independently of the plotting script.
x <- fread("23_active_domains/tables/plot_comparisons.tsv")[version=="Historical",!"version"]
source <- "../reviews/opus_audit/me3_matching"
m <- fread(file.path(source,"results/matched_excess.tsv"))[contrast=="active:up-vs-none"]
v <- fread(file.path(source,"verify/results/v_strat.tsv"))[spec=="full5x3x3x3x3" & comparator=="none"]
a <- rbind(m[method=="ebal",.(pair,estimate=excess_raw,method="Unadjusted")],
           m[method=="ebal",.(pair,estimate=excess_adj,method="Entropy balancing")],
           m[method=="cem3",.(pair,estimate=excess_adj,method="Matched thirds")],
           v[,.(pair,estimate=excess,method="Stratified runs")])
a[,question:="H2AK119ub gain versus no call"]
m <- fread(file.path(source,"results/converse_balance.tsv"))[group=="all_active"]
v <- fread(file.path(source,"verify/results/v_converse.tsv"))[group=="all_active" & spec=="ub_chg5_ublvl3_aclvl3_width3_me3p12_3"]
b <- rbind(m[,.(pair,estimate=excess_raw,method="Unadjusted")],
           m[,.(pair,estimate=excess_adj,method="Entropy balancing")],
           v[,.(pair,estimate=excess,method="Stratified runs")])
b[,question:="H3K27ac loss versus stable"]
compare_tables("23i_points",x,rbind(a,b),c("pair","method","question"),"estimate",2e-7,5e-5)
diagnostic <- fread("verification/chromatin/23h_solver.tsv")[!is.na(ess_R)]
print(diagnostic[,.(n=.N,maximum_size_difference=max(abs(ess_R-ess_previous)),
                   largest_moment_change=max(abs(gap_R-gap_previous)))])
