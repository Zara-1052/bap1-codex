# Rscript verification/external/check_87u0910.R
source("verification/external/limit_compare.R")
tests <- list()
map <- readRDS(file.path(limit_tables,"specificity_members.rds"))
membership <- read_npz(file.path(capture,"specificity.npz"))
stopifnot(setequal(names(membership),c(names(map$choices),names(map$fifths))))
for (k in names(membership)) {
  x <- if (k %in% names(map$choices)) as.integer(map$choices[[k]]) else map$fifths[[k]]-1L
  tests[[k]] <- compare_tables(data.frame(membership=x),data.frame(membership=membership[[k]]),k)
}
tests$inputs <- check_profile("specificity_balance",c("target","subset","feature"))
tests$sites <- check_profile("specificity",c("target","subset","age","mark","zone"))
tests$fifths <- check_profile("quintiles",c("target","age","date","rank"))
tests$flank <- check_profile("flank_subtraction",c("age","target","fraction"))
thin <- c("age","target","iteration","proportion")
tests$hash <- compare_tables(limits_table("thinning_hash"),file.path(capture,"thinning_hash.tsv"),
                            "thinned counts",thin)
tests$thin <- check_profile("thinning",thin)
cat(length(membership),"complete atlas partitions,",nrow(limits_table("thinning_hash")),"random matrices\n")
save_comparison(do.call(rbind,tests),"verification/external/87u0910.tsv")
