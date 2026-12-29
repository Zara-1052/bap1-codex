# Rscript verification/external/check_57t.R
source("verification/external/em_tests.R")
input <- readRDS(file.path(em_tables,"local_endpoints.rds"))
records <- read_tsv(file.path(em_tables,"rescaling_screens.tsv.gz"))
key <- c("group","source","endpoint","low","high")
screen <- c(key,"pair","screen")
members <- records[screen]
members$sha <- vapply(seq_len(nrow(members)),function(i) {
  x <- members[i,]
  sites <- input[[paste(x$pair,x$screen,sep="_")]][[do.call(paste,x[key])]]
  em_hash(t(sites-1L))
},"")
# Match ordered sampled endpoints and counts exactly. Two products
# of percentages allow 1e-8 squared points for summation. Compare all
# 16 historical matches to the independent review and original report.
tests <- list(em_membership(members,"rescale_2",screen),
   em_test("rescaling_screens","rescale_2",screen,1e-8,0,c("directions","distinct_pairs","windows")),
   em_test("rescaling","rescale_2",c(key,"metric"),1e-8,0,character(),c("value","lo","hi",pair_labels)))
review <- read_tsv("../reviews/em_alternatives/results/local_screens.tsv.gz")
old <- subset(review,minimum==3 & orientation=="other_sex" & separation=="all")
new <- subset(records,source=="extra_ctrl" & endpoint=="strand_mean" & low==2 & high==499 &
                        group %in% c("gain","loss"))
fields <- c("group","screen","pair","directions","distinct_pairs","windows",
            "gap_C","gap_M","neighbor_C","neighbor_M","Mc_times_Cn","Cc_times_Mn","residual")
tests$review <- compare_tables(new[fields],old[fields],"independent directed comparison",fields[1:3],
                fields[7:13],1e-8,5e-12)
save_comparison(do.call(rbind,tests),"verification/external/57t.tsv")
