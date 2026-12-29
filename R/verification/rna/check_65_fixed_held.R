# Rscript verification/rna/check_65_fixed_held.R (mariner_env).
source("verification/rna/overlap_checks.R")
old <- "verification/rna/iterations/65_fixed/held"
weights <- readRDS(file.path(direct,"held_weights.rds"))
for (key in names(weights)) for (adjust in names(weights[[key]])) {
  label <- paste(sub(" ","_",key),adjust,sep="_")
  ref <- readRDS(file.path(old,paste0(label,".rds")))
  d <- weights[[key]][[adjust]]
  stopifnot(identical(d$train,ref$train),identical(d$test,ref$test))
  check(data.frame(dev_id=d$dev_id,stratum=d$stratum,d$weights),
        data.frame(dev_id=ref$dev_id,stratum=ref$stratum,ref$weights),label,atol=1e-14,rtol=1e-12)
}
check(read_o("held.tsv",direct),read_o("held.tsv",final),"held summaries",signed="effect")
z <- read_o("counts.tsv.gz",direct)
source <- readRDS(file.path(old,"paired_rows.rds"))
support <- read_o("summit_support.tsv.gz",direct)
eligible <- support[support$contained & support$wider,]
expected <- data.frame(dev_id=z$dev_id[source$summit],peak_start=z$start[source$full],
       peak_end=z$end[source$full],summit_start=z$start[source$summit],summit_end=z$end[source$summit])
check(eligible[names(expected)],expected,"contained wider pairs")
for (item in c("summit_samples.tsv","summit_share.tsv")) {
  check(read_o(item,direct),read_o(item,final),item,signed=c("signal","effect"))
}
# Retest all 24 raw prevalences and 144 independently expressed
# collection and pair summaries from 65z3.
tests <- read_o("tests.tsv.gz",direct)
rates <- read_o("enrichment.tsv",direct)
rates <- rates[rates$scope=="all",]
stopifnot(nrow(rates)==24L)
measure <- function(i) {
  row <- rates[i,]
  x <- tests[tests$region==row$region & tests$method==row$norm,]
  y <- z[z$region==row$region,]
  stopifnot(identical(x$dev_id,y$dev_id))
  a <- y$group==if (row$group=="up_vs_dn") "up" else row$group
  b <- if (row$group=="up_vs_dn") y$group=="dn" else !a
  hit <- x$eligible & x$q<.05 & ((x$coefficient>0)==(row$response=="up"))
  data.frame(hits=sum(a & hit),n=sum(a & x$eligible),ref_hits=sum(b & hit),ref_n=sum(b & x$eligible))
}
rebuilt <- do.call(rbind,lapply(seq_len(nrow(rates)),measure))
check(rates[names(rebuilt)],rebuilt,"24 repeat prevalence cells")
d <- read_o("validation_profiles.tsv",direct)
x <- subset(read_o("signal.tsv",direct),scope=="all" & series=="lab_six" &
        standardize %in% c("none","marks","signal_width","joint"))
stopifnot(nrow(x)==144L)
check(x[names(d)],d,"144 repeat effects",key=c("region","contrast","standardize","metric","arm"),signed="effect")
save_checks("fixed_held")
