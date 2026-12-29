# 48_inside_genes/four_contrasts.R
# M is the H3K27me1 response, K is H3K36me2. Thresholds are medians
# in the relevant parent panel, so low and high denote relative changes.
source("48_inside_genes/gene_pieces.R")
four_tests <- rbind(diag(4),
  lowM_highK_minus_highM_lowK=c(0,1,-1,0),
  K_average=c(-.5,.5,-.5,.5),
  M_average=c(-.5,-.5,.5,.5),
  high_both_minus_low_both=c(-1,0,0,1),
  difference_of_differences=c(1,-1,-1,1),
  K_at_highM=c(0,0,-1,1),K_at_lowM=c(-1,1,0,0),
  M_at_highK=c(0,-1,0,1),M_at_lowK=c(-1,0,1,0))
rownames(four_tests)[1:4] <- colnames(four_tests) <- four_arms
focal <- "lowM_highK_minus_highM_lowK"
stopifnot(all(four_tests[focal, ]==four_tests["K_average", ]-four_tests["M_average", ]))
