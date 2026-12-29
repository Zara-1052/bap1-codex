# 65_histones/03_adult/pileup_agreement.R
# Compare a reported SEACR signal with fragment-based measurements at
# exactly the same peaks. Shared by the 65p identity and class tests.

agreement <- function(reported,observed) {
  stopifnot(length(reported)==length(observed),!anyNA(observed),all(reported>0))
  positive <- observed>0
  ratio <- reported[positive]/observed[positive]
  data.frame(n=length(observed),n_pos=sum(positive),exact=sum(observed==reported),
     within10=sum(abs(observed-reported)<=.1*reported),median_ratio=median(ratio),
     sd_log2=if (length(ratio)>2L) sd(log2(ratio)) else NA_real_)
}
# Extract the two independently saved peak populations in a flat
# frame. Each record keeps its laboratory sheet ID and accession.
pileup_rows <- function(records,field) {
  do.call(rbind,lapply(records,function(x) {
    d <- x[[field]]
    d$run <- x$library$run
    d
  }))
}
