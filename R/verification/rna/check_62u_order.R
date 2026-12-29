# From research/R   Rscript verification/rna/check_62u_order.R
source("verification/rna/integrated_checks.R")
name <- "coverage_sensitivity.tsv"
key <- c("mature","mode","model","suffix","screen_batch","held_sex","held_batch","profiles")
q <- "verification/rna/iterations/62_68_order"
ordered <- "verification/rna/iterations/62u_order"
handoff <- read62("coverage_sensitivity_handoff.tsv",ordered)
checks <- list(integrated_table(name,key,handoff),integrated_table(name,key,handoff,raw=FALSE))
# The unrounded route must give the same extrema, same bound decisions
# and the same calibrated effects as 62q with matching profile count.
for (d in c(out,ordered)) {
  full <- read62(name,d)
  prior <- read62("coverage_sensitivity_handoff.tsv",d)
  stopifnot(identical(full[c(key,"lower","upper")],handoff[c(key,"lower","upper")]),
            all(sign(full$excess)==sign(handoff$excess)),all((full$minimum_variation>1)==(handoff$minimum_variation>1)))
  ref <- read62("matched_reference_screens.tsv",if(d==out) out else q)
  ref <- ref[ref$early_refs,]
  ref$profiles <- ref$mature+3
  y <- subset(full,profiles==mature+3)
  checks[[length(checks)+1L]] <- compare_sheet(
    data.frame(y[key],Ac_minus_KR=y$observed,range=y$span,excess=y$excess),
    ref[c(key,"Ac_minus_KR","range","excess")],paste("full internal consistency",d),key,
    signed=c("Ac_minus_KR","excess"))
}
ordinary <- read62("coverage_sensitivity_handoff.tsv")
full <- read62(name)
summary <- do.call(rbind,lapply(c("observed","span","excess","minimum_variation"),function(column) {
  change <- ordinary[[column]]-handoff[[column]]
  data.frame(ordinary[key],column,ordinary=ordinary[[column]],ordered=handoff[[column]],
             full=full[[column]],order_delta=change,text_delta=full[[column]]-ordinary[[column]],
             sign_changed=sign(full[[column]])!=sign(handoff[[column]]))
}))
write_precise(summary,file.path(products,"62u_impact.tsv"))
stopifnot(!any(summary$sign_changed))
write_checks(do.call(rbind,checks),file.path(products,"62u_order.tsv"))
