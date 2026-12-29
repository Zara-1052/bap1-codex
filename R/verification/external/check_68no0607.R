# Rscript verification/external/check_68no0607.R
# Compare individual words and require exact membership, sign counts,
# presence of ties and all support weights. Allow half a digit on
# 10-digit scores and 1e-10 points near zero after summing weighted rates.
source("verification/external/nano_compare.R")
source("68_orientation/oriented_rates.R")
keys <- c("sample","split")
rates <- c("gain","gain_median","loss","loss_median","difference","difference_median")
features <- c("dA","combined","first","TET1","TET2",
     paste0("gain_",c("T","M","H","fail")),paste0("loss_",c("T","M","H","fail")))
ev <- list(compare_nano(orientation_tables,"context_matches.tsv.gz",c(keys,"word"),features,1e-10,5.1e-10),
       compare_nano(orientation_tables,"context_support.tsv",c(keys,"subset","profile","minimum"),
          rates,1e-10,5.1e-10),
       compare_nano(orientation_tables,"context_exclusions.tsv",c(keys,"subset","excluded"),rates,1e-10,5.1e-10))
save_comparison(do.call(rbind,ev),"verification/external/68no0607.tsv")
