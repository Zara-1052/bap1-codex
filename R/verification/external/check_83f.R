# Rscript verification/external/check_83f.R
# Require all ordered source and group assignments, density and sign
# thresholds exactly. Float32 inputs are compared before text export.
# Means allow 1e-11 absolute plus 5.1e-11 relative for the review's
# 11-significant-digit display.
source("verification/core/compare.R")
source("shared/formats.R")
replay <- "verification/external/iterations/83/counts"
old <- "../reviews/synthesis_recount/results"
here <- "83_local_chemistry/tables"
capture <- function(name) read_parquet(file.path(replay,paste0(name,".parquet")))
tests <- list()
tests$eligible <- compare_tables(readRDS(file.path(here,"pre.rds")),capture("eligible"),"eligible")
sites <- read_tsv(file.path(here,"all_screen_loci.tsv.gz"))
tests$loci <- compare_tables(sites,capture("all_screen_loci"),"loci")
reported <- read_tsv(file.path(old,"all_screen_loci.tsv.gz"))
reported$passed_f <- as.logical(reported$passed_f)
reported$passed_m <- as.logical(reported$passed_m)
fields <- c("core_0","core_1","outer_0","outer_1","core_CAC","mid_CAC")
tests$reported <- compare_tables(sites,reported,"loci text",NULL,fields,1e-11,5.1e-11)
d <- read_tsv(file.path(here,"counts.tsv"))
key <- c("screen","group","arm")
means <- c("core","outer","CAC_core","CAC_mid")
tests$counts <- compare_tables(d,capture("counts"),"patterns",key,means,1e-11)
tests$text <- compare_tables(d,file.path(old,"counts.tsv"),"counts text",key,means,1e-11,5.1e-11)
# The source repeated the joint disjoint pass once per group. Check
# both repetitions against the single pass used in R, in identical order.
a <- read_tsv(file.path(here,"disjoint.tsv.gz"))
b <- capture("disjoint")
counter <- 0L
for (screen in c("w11","w12","w21","w22")) for (group in c("Ac","KR"))
  for (label in c("both_disjoint","pre_disjoint")) {
    counter <- counter+1L
    x <- a[a$screen==screen & a$arm==label,c("row","group")]
    y <- b[b$call==counter,c("row","group")]
    name <- paste(screen,group,label)
    tests[[name]] <- compare_tables(x,y,name)
  }
save_comparison(do.call(rbind,tests),"verification/external/83f.tsv")
