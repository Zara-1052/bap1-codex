# Rscript verification/external/check_80n.R
# Apply the predeclared model tolerance after the display factor of 100.
source("verification/core/compare.R")
old <- "../investigations/discordance/results"
original <- do.call(rbind,lapply(c("linear","tree"),function(method)
        read_tsv(file.path(old,paste0(method,"_results.tsv")))))
groups <- c("added_histone_U","added_acetylation","added_RNA","added_architecture")
targets <- c("adult_T","adult_share","all_CAC_diff")
d <- original[original$cohort=="all" & original$comparison %in% groups & original$outcome %in% targets, ]
d$gain <- 100*d$delta
d$lower <- 100*d$genome_lo
d$upper <- 100*d$genome_hi
x <- read_tsv("80_discordance/tables/prediction_plot.tsv")
stopifnot(nrow(x)==36L,length(unique(x$line))==12L,all(x$lower> -.45 & x$upper<12),
          all(x$fit=="Trees, counts" | x$method=="linear"),all(x$fit!="Ridge, ranks" | x$mode=="rank"))
keys <- c("outcome","comparison","mode","method")
fields <- c("before","after","delta","genome_lo","genome_hi","gain","lower","upper")
check <- compare_tables(x[names(d)],d,"regional display",keys,fields,5e-8)
save_comparison(check,"verification/external/80n.tsv")
