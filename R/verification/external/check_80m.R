# Rscript verification/external/check_80m.R
# Verify all four date roles, original and percentile-based calls
# and denominators. Allow 2e-13 on individual log ratios, and the
# original 1e-10 allowance for the held means across many loci.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
ref <- "../investigations/discordance/results"
old <- "../investigations/temporal_order/results"
out <- "80_discordance/tables"
tests <- list()
tests$split <- compare_tables(file.path(out,"splits.tsv"),file.path(ref,"splits.tsv"),"selection dates")
observed <- read_tsv(file.path(out,"selection_support.tsv.gz"))
original <- read_tsv(file.path(old,"element_effects.tsv.gz"))
tests$eligibility <- compare_tables(observed[c("id","keep")],data.frame(id=original$id,keep=original$base_ok),
                                   "minimum totals")
a <- readRDS(file.path(out,"selections.rds"))
b <- read_parquet(file.path(ref,"selections.parquet"))
fields <- setdiff(names(b),c("ref","split","rank","group"))
stopifnot(!anyDuplicated(a[c("ref","split")]))
tests$decisions <- compare_tables(a,b,"peak selection",c("ref","split"),fields,2e-13)
previous <- read_tsv(file.path(old,"heldout_groups.tsv"))
now <- read_tsv(file.path(out,"held_means.tsv"))
stopifnot(nrow(previous)==nrow(now),all(previous$n==now$n),all(now$used_in_check==(now$n>=20)))
keys <- c("adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac")
i <- now$used_in_check
tests$held <- compare_tables(now[i,keys],previous[i,keys],"held-out changes",numeric_fields=keys,atol=1e-10)
bounds <- read_tsv(file.path(out,"selection_thresholds.tsv"))
expected <- do.call(rbind,lapply(split(b,b$split),function(d) {
   u <- quantile(d$sel_ub,c(.3,.6,.7),names=FALSE)
   ac <- quantile(d$sel_ac,c(.3,.4,.7),names=FALSE)
   data.frame(split=d$split[1],ub30=u[1],ub60=u[2],ub70=u[3],ac30=ac[1],ac40=ac[2],ac70=ac[3])
}))
tests$cuts <- compare_tables(bounds,expected,"percentile thresholds","split",names(bounds)[-1],2e-13)
save_comparison(do.call(rbind,tests),"verification/external/80m.tsv")
