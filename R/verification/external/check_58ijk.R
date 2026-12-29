# Rscript verification/external/check_58ijk.R
source("verification/external/strand_sensitivity.R")
tests <- list()
key <- c("group","rule","method","chemical","weight")
slot <- c(key,"screen","sex")
tests$partition_support <- sensitivity_test("partition_support","products",c(slot,"stage"))
tests$partition_slots <- sensitivity_test("partition_slots","products",c(slot,"effect","endpoint"))
tests$partition <- sensitivity_test("partition","products",c(key,"effect","endpoint"))
key <- c("group","rule","method","mode")
slot <- c(key,"screen","sex","effect")
tests$weighted_support <- sensitivity_test("weighted_support","products",slot)
tests$weighted_screens <- sensitivity_test("weighted_screens","products",c(slot,"quantity"))
tests$weighted <- sensitivity_test("weighted","products",c(key,"effect","quantity","side"))

# The partition selections were verified in 58g. The joint depth
# two rule also enters the repeated-product analysis. Compare every
# signed dyad by array hash, including the low-support cases.
data <- paired_strands()
directions <- side_definitions(data$design)
jobs <- chemical_assignments()
sets <- lapply(jobs,function(job) screen_sites(data$panel,job$screen))
old <- read_tsv(file.path(raw,"products/weighted_sites.tsv"))
new <- read_tsv(file.path(evoc_tables,"weighted_support.tsv.gz"))[slot]
new$sha <- vapply(seq_len(nrow(new)),function(i) {
  r <- new[i,]
  d <- if (r$rule=="joint2") data$joint else data$common
  mask <- sets[[paste0(r$screen,r$sex)]][[r$group]]
  s <- oriented_sites(mask,directions[[r$method]],d,as.integer(substr(r$rule,nchar(r$rule),nchar(r$rule))),
                      data$chrom,data$panel$start)
  selection_hash(s$index,s$reverse)
},"")
tests$sites <- compare_tables(new,old,"weighted dyads",slot)
cat("Every signed selection checked on",nrow(new),"weighted comparisons\n")
save_comparison(do.call(rbind,tests),"verification/external/58ijk.tsv")
