# 65_methylation_context/section_65m11_decile_ties.R
# Do gene bodies change less often when the amount of information is comparable?
# Unit    A pooled decile of BED-reported coverage, or a tested interval within it.
# Inputs  65m09 BED values, 65m05 aligned laboratory fractions and 65m01 BEDs.
# Outputs 65_methylation_context/tables/{decile_membership.rds,decile_comparison.tsv,
#         decile_changes.tsv,extract_deciles.tsv,matched_extract_fits.rds}.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m11_decile_ties.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/call_expectations.R")
source("65_methylation_context/extract_models.R")
lab <- readRDS(file.path(tables,"expectation_laboratory.rds"))
inputs <- readRDS(file.path(tables,"extract_inputs.rds"))
beds <- readRDS(file.path(tables,"tested.rds"))

# 1. Two historical readers can split exact ties. Preserve each
# decimal parser. Then recover the count on the integer scale across
# the eight pools before converting back to the per-pool value.
pd <- reticulate::import("pandas",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
original <- unlist(lapply(contexts,function(ctx) {
  d <- beds[[ctx]]
  old <- pd$read_csv(bed_file(ctx,"mc"),sep="\t",usecols=list("mean_coverage"))
  coverage <- array_from_file(old[["mean_coverage"]]$to_numpy())
  stopifnot(length(coverage)==nrow(d),max(abs(coverage-d$mean_coverage))<1e-10)
  (coverage*d$num_contexts)[d$Chromosome %in% autosomes]
}),use.names=FALSE)
calls <- lab$info*8
stopifnot(max(abs(calls-round(calls)))<1e-6)
membership <- lab
membership$original_info <- original
membership$integer_info <- round(calls)/8
membership$original <- information_decile(array_from_file(np$log10(original)))$id
membership$integer <- information_decile(log10(membership$integer_info))$id
changed <- membership %>% filter(original!=integer | dec!=integer)
print(changed,digits=17)
saveRDS(membership,file.path(tables,"decile_membership.rds"))
write_precise(changed,file.path(tables,"decile_changes.tsv"))

# 2. Compare every interval, then show only the consequences for counts
# and rates at each decile. The call itself stays fixed throughout.
summaries <- list()
for (method in c("original","dec","integer")) {
  summaries[[method]] <- membership %>% group_by(decile=.data[[method]],context) %>%
    summarise(size=n(),mean=100*mean(sig_auto),calls=sum(sig_auto),.groups="drop")
}
rates <- bind_rows(summaries,.id="order")
write_precise(rates,file.path(tables,"decile_comparison.tsv"))

# 3. Follow the independent v7 check. Assign deciles with every BED
# row, retain first occurrences by coordinate, then fit the angular
# model on those unique extracts with the original all-row rule.
# The filtered comparison from 65m05 uses the same coordinates.
filtered <- read.delim(file.path(tables,"extract_tests.tsv.gz"))
profiles <- fits <- list()
for (ctx in c("genes","shores","shelves")) {
  d <- inputs[[paste0(ctx,"_mc")]]
  stopifnot(all(d$rows$complete))
  terms <- pool_contrasts(d$meta)
  design <- cbind(1,terms[,c("G","S","B")])
  y <- asin(sqrt(pmin(pmax(d$y,0),1)))
  model <- moderate_context(y,design,d$rows$num_contexts,screen="all")
  fits[[ctx]] <- fit_components(model,d$rows$num_contexts)
  ca <- moderated_term(model,"G")
  reference <- filtered %>% filter(context==ctx,mark=="mc")
  stopifnot(identical(reference$row,d$rows$row))
  by_row <- membership %>% filter(context==ctx)
  pos <- match(d$rows$row,by_row$row)
  stopifnot(!anyNA(pos))
  profiles[[ctx]] <- by_row[pos,] %>%
    mutate(q_pool=ca$q,q_filtered=reference$q) %>% group_by(dec,context) %>%
    summarise(n=n(),lab=sum(sig_auto),pool=sum(q_pool<.05),filtered=sum(q_filtered<.05),
      median_information=median(linfo),.groups="drop") %>%
    mutate(lab_pct=100*lab/n,pool_pct=100*pool/n,filtered_pct=100*filtered/n)
}
by_decile <- bind_rows(profiles) %>% arrange(dec,context)
print(by_decile %>% filter(dec>=8),width=Inf)
saveRDS(fits,file.path(tables,"matched_extract_fits.rds"))
write_precise(by_decile,file.path(tables,"extract_deciles.tsv"))
cat("Saved three decile assignments and all three matched-coverage models in",tables,"\n")
