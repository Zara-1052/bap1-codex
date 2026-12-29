# Rscript verification/rna/check_65gg22.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
fig <- "65_gst_genes/figures"
checks <- list()
rates <- read4("denominator_rates.tsv",fig)
category <- audit_data("overlap_categories.tsv")
category <- category[category$population=="legacy_q_dedup_inclusive",]
fields <- c("up_only","down_only","both")
denom <- rep(category$N,3L)
observed <- unlist(category[fields])
expected <- data.frame(methylation=rep(category$methylation,3L),N=denom,
  neither=rep(category$neither,3L),n=observed,pct=100*observed/denom,
  position=rep(1:3,3L)+rep(c(-.24,0,.24),each=3))
expected_rates <- expected
checks$rates <- compare_audit("nine bar heights and labels",rates[rates$version=="historical",],
        reference=expected)
x <- read4("denominator_overlap.tsv",fig)
expected <- subset(audit_data("overlap_odds.tsv"),
            population=="legacy_q_dedup_inclusive" & estimand!="legacy_events")
fields <- c("estimand","conditional_OR","ordinary_CI_low","ordinary_CI_high")
checks$b <- compare_audit("three conditional intervals",x[x$version=="historical",],
                          reference=expected[fields],tol=1e-8)
x <- read4("denominator_joint.tsv",fig)
checks$c <- compare_audit("four cache comparisons",x[1:4,],
       reference=audit_data("coordinated_GST_enrichment_revisions.tsv"),tol=1e-8)
x <- read4("denominator_ratio.tsv",fig)
checks$d <- compare_audit("three reciprocal directions",x,reference=audit_data("ratio_model_revisions.tsv")[1:3,],
                           tol=1e-10,signs="rho_ratio")
new <- query_genes("overlap_categories.tsv")
new <- subset(new,population=="interval_records_autosomal_gtf")
new <- new[match(category$methylation,new$methylation),]
expected <- expected_rates
expected$N <- rep(new$N,3L)
expected$neither <- rep(new$neither,3L)
expected$n <- unlist(new[c("up_only","down_only","both")])
expected$pct <- 100*expected$n/expected$N
checks$restored <- compare_audit("restored bar heights and labels",rates[rates$version=="restored",],
        reference=expected)
finish_gst(checks,"g22")
