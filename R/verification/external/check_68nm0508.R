# Rscript verification/external/check_68nm0508.R
# Ten significant digits in original releases require relative 5.1e-10
# including parsing. Allow 3e-9 points near zero for differenced systems
# and recomputed jackknives. Keep the sign and interval checks separate.
suppressPackageStartupMessages(library(dplyr))
source("verification/external/nano_compare.R")
source("68_amount/analysis_sets.R")
data.table::setDTthreads(1L)
ev <- list()
keys <- c("group","version","kind","sample","model","predictor","outcome")
check_summary <- function(file,by=keys) compare_nano(amount_tables,file,by,interval_fields,3e-9,5.1e-10)
for (stage in names(stages)) {
  for (label in c("slopes","differences")) {
    file <- paste0(stage,"_",label,".tsv.gz")
    ev[[file]] <- check_summary(file)
    d <- read_tsv(file.path(amount_tables,file))
    check_limits(d)
    if (label!="slopes") next
    y <- d %>% filter(sample %in% c(mouse_ids,lab_ids,tech_ids,"mice")) %>%
          select(all_of(keys),value) %>% tidyr::pivot_wider(names_from=outcome,values_from=value)
    if (!"untyped" %in% names(y)) y$untyped <- 0
    stopifnot(!anyNA(y[c("T","H","M","amount","composition")]),
        max(abs(y$T-y$H-y$M-coalesce(y$untyped,0)))<1e-8,
        max(abs(y$H-y$amount-y$composition))<1e-8)
    if (stage!="laboratory") {
      m <- d %>% filter(sample %in% c(mouse_ids,"mice")) %>% select(all_of(keys),value) %>%
             tidyr::pivot_wider(names_from=sample,values_from=value)
      stopifnot(max(abs(m$mice-(m$CBM2+m$CBM3)/2))<1e-9)
    }
  }
}
for (file in c("key_slopes.tsv","levels.tsv","sensitivities.tsv.gz")) ev[[file]] <- check_summary(file)
ev$replicates <- check_summary("replicates.tsv",setdiff(keys,c("version","model")))
ev$preferences <- check_summary("preference_comparison.tsv",setdiff(keys,c("version","sample")))
ev$scales <- check_summary("scale_contrasts.tsv.gz",c(setdiff(keys,"kind"),"comparison"))
elig <- c("tile_pct_min","tile_pct_max","dyad_pct_min","dyad_pct_max")
ev$eligibility <- compare_nano(amount_tables,"eligibility.tsv",c("group","stage"),elig,1e-12,5.1e-10)
# Recheck the two independent lab designs at full precision as well
# as the original group maxima. Each maximum compares 10 and 11 digit
# exports. Individual exact counts and between-method estimates below.
link <- read_tsv(file.path(amount_tables,"lab_alignment.tsv.gz"))
fields <- c("value","lo","hi","tiles_min","tiles_max","dyads_min","dyads_max")
one <- function(tag) setNames(link[paste0(fields,tag)],fields)
ev$lab <- compare_tables(one("_here"),one("_parent"),"paired lab",numeric_fields=fields[1:3],atol=1e-8)
ev$parent <- compare_nano(amount_tables,"reference_check.tsv",c("group","outcome"),"max",1e-10)
stopifnot(nrow(link)==7600L)
tab <- bind_rows(ev)
write_precise(subset(tab,sign_changes>0),"verification/external/68nm0508_signs.tsv")
save_comparison(tab,"verification/external/68nm0508.tsv")
