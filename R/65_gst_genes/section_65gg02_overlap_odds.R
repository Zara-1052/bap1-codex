# 65_gst_genes/section_65gg02_overlap_odds.R
# How much does the 5mCG association depend on which GST outcome we count?
# Unit    A 2 x 2 table, then the same table excluding one chromosome.
# Inputs  65gg01 annotated intervals with gains, losses and tested peak counts.
# Outputs 65_gst_genes/tables/{overlap_odds,overlap_omissions,overlap_changes}.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg02_overlap_odds.R

source("65_gst_genes/gene_inputs.R")
studies <- query_genes("overlap_inputs.rds")
endpoints <- c("legacy_events","any_up","any_down","up_only_given_unambiguous")

# 1. Does 5mCG direction predict any GST gain? Count genes in both
# directions as gains for this question. The historical table counted
# them in both columns and left out every gene with neither outcome.
events <- function(d,estimand) {
  higher <- d$direction=="hyper"
  lower <- d$direction=="hypo"
  up <- d$up_count>0
  down <- d$down_count>0
  outcome <- switch(estimand,
    legacy_events=cbind(up,down),
    any_up=cbind(up,!up),
    any_down=cbind(down,!down),
    up_only_given_unambiguous=cbind(up & !down,down & !up))
  if (estimand!="legacy_events") stopifnot(all(rowSums(outcome)<=1L))
  cbind(hyper_event1=higher & outcome[,1],hyper_event2=higher & outcome[,2],
        hypo_event1=lower & outcome[,1],hypo_event2=lower & outcome[,2])
}
d <- studies$interval_records_autosomal_gtf
print(colSums(events(d,"any_up")))
print(colSums(events(d,"legacy_events")))
log_odds <- function(n) log(n[1]*n[4]/(n[2]*n[3]))

# 2. An ordinary Fisher interval treats gene intervals as independent.
# Omit each autosome in turn for an interval measuring genomic influence.
# In the all-chromosome comparisons the omission interval still concerns
# autosomes only. Neither procedure resamples the four pools per group.
estimate <- function(d,population,estimand) {
  indicator <- events(d,estimand)
  cells <- colSums(indicator)
  ordinary <- gst_odds(cells[1],cells[2],cells[3],cells[4])
  auto <- d$chr %in% autosomes
  full <- log_odds(colSums(indicator[auto,]))
  kept <- t(vapply(autosomes,function(chr)
      colSums(indicator[auto & d$chr!=chr,,drop=FALSE]),cells))
  if (any(kept==0)) {print(kept); stop("A deletion leaves an empty cell")}
  deleted <- apply(kept,1,log_odds)
  n <- length(deleted)
  se <- sqrt((n-1)/n*sum((deleted-mean(deleted))^2))
  width <- qt(.975,n-1)*se
  effect <- data.frame(population,estimand,t(cells),sample_OR=exp(log_odds(cells)),
     conditional_OR=ordinary$OR,ordinary_CI_low=ordinary$CI_low,
     ordinary_CI_high=ordinary$CI_high,ordinary_p=ordinary$fisher_p,
     autosome_OR=exp(full),chr_omit_low=exp(full-width),chr_omit_high=exp(full+width),
     valid_exclusive_table=estimand!="legacy_events",row.names=NULL)
  omissions <- data.frame(population,estimand,removed=autosomes,kept,log_OR=deleted)
  list(effect=effect,omissions=omissions)
}
example <- estimate(d,"interval_records_autosomal_gtf","any_up")
print(example$effect)
print(head(example$omissions))

# 3. Keep legacy calculations only for explaining the reported number.
# Both measured and all-DNA intervals are useful, depending on whether
# the question requires a GST test in that gene before testing its sign.
results <- list()
for (name in names(studies)) {
  cohort <- studies[[name]]
  for (measured in c(FALSE,TRUE)) {
    selected <- if (measured) cohort[cohort$tested_count>0,] else cohort
    population <- if (measured) paste0(name,"_GST_tested") else name
    for (estimand in endpoints)
      results[[paste(population,estimand)]] <- estimate(selected,population,estimand)
  }
}
odds <- do.call(rbind,lapply(results,"[[","effect"))
omissions <- do.call(rbind,lapply(results,"[[","omissions"))
write_precise(odds,file.path(gene_out,"overlap_odds.tsv"))
write_precise(omissions,file.path(gene_out,"overlap_omissions.tsv"))
print(subset(odds,population=="legacy_q_dedup_inclusive"))

# 4. Keep the old q decisions fixed to isolate an endpoint correction.
# A change in the tested set can matter even if no gain or loss changes.
changes <- function(first,second) {
  a <- studies[[first]]
  b <- studies[[second]]
  stopifnot(identical(a[dmr_key],b[dmr_key]))
  data.frame(first,second,intervals=nrow(a),changed_gain=sum(a$up_count!=b$up_count),
       changed_loss=sum(a$down_count!=b$down_count),
       changed_class=sum(a$gst_class!=b$gst_class),
       changed_tested_count=sum(a$tested_count!=b$tested_count),
       changed_eligibility=sum((a$tested_count>0)!=(b$tested_count>0)))
}
deltas <- rbind(changes("legacy_q_dedup_inclusive","legacy_q_dedup_half_open"),
                changes("interval_records_autosomal_half_open","interval_records_autosomal_gtf"))
print(deltas)
write_precise(deltas,file.path(gene_out,"overlap_changes.tsv"))
cat("Saved",nrow(odds),"tables with",nrow(omissions),"omissions in",gene_out,"\n")
