# Rscript verification/external/check_57x1112.R
source("verification/external/em_review.R")
support <- read_tsv(file.path(review_folder,"ordering_support.tsv"))
sites <- readRDS(file.path(review_folder,"reversal_sites.rds"))
review <- lapply(sites,function(x) {
  x[,1:2] <- x[,1:2]-1L
  x
})
key <- c("group","test","discovery","minimum_pp")
counts <- c("eligible","selected","after_omission","windows")
# Exact ordered discovery memberships including every unsupported case.
# Allow 1e-8 points squared for aggregation of products up to 10000.
checks <- c(list(
   review_members("order",support,key,review),
   em_test("ordering_support","order",c(key,"pair","screen"))),
   review_tests("order","ordering",key,counts,1e-8))
selected <- readRDS(file.path(review_folder,"ordered_members.rds"))
measure <- read_tsv(file.path(review_folder,"ordered_changes_screens.tsv.gz"))
fields <- c("discovery","minimum_pp")
checks <- c(checks,list(review_members("ordered_changes",measure,fields,lapply(selected,function(z) z-1L))),
  review_tests("ordered_changes","ordered_changes",fields,
      c("eligible","selected","discovery_higher_is_forward"),1e-8))
# The product is invariant to either a common sign reversal or a swap.
before <- read_tsv(file.path(review_folder,"ordering_screens.tsv.gz"))
old <- subset(before,group=="gain" & test=="changes" & minimum_pp<=15)
pair <- c(fields,"pair","screen","eligible","selected","product")
checks$product <- compare_tables(measure[pair],old[pair],"direct product",pair[1:4],"product",1e-10)
save_comparison(do.call(rbind,checks),"verification/external/57x1112.tsv")
