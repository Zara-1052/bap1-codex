# 29_normal_reference/section_29no12_event_frequencies.R
# Could similar average RNA changes hide a difference in how often genes increase?
# Unit    a weighted event among long expressed genes or among active ub-gain sites
# Inputs  29no09 pooled weights, 29c14 gene calls, 29r18 region calls and 29no10 chromosome resamples
# Outputs 29_normal_reference/tables/ normal_matched weights, outcomes, support and frequency intervals
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no12_event_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_matching.R")
source("29_visibility/weighted_events.R")
out <- normal_root
sets <- readRDS(file.path(out,"pooled_assignments.rds"))
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
sites <- measurement_group("sites")
genes <- measurement_group("long")
raw <- fread("29_raw/tables/precision/raw_adult_site_map30.tsv.gz")

# 29no12.1  Distinguish the direction screen and the FDR screen ----
# The fitted gene effects and adjusted p values came from
# different assays. A missing estimate or missing q value
# cannot meet the corresponding test. Keep event-free genes
# in the denominator, as in this descriptive analysis.
calls <- genes[,.(id,chrom,name,gene_bp,me1,q_me1,adult,q_adult,adult_lfc,adult_q,center,landmark=id,hidden)]
columns <- list(me1=c("me1","q_me1"),me3=c("adult","q_adult"),RNA=c("adult_lfc","adult_q"))
for (mark in names(columns)) {
  effect <- calls[[columns[[mark]][1L]]]
  q <- calls[[columns[[mark]][2L]]]
  positive <- !is.na(effect) & effect>0
  negative <- !is.na(effect) & effect<0
  significant <- !is.na(q) & q<.05
  calls[,(paste0(mark,c("_increase","_decrease","_positive","_negative"))):=
      list(positive & significant,negative & significant,positive,negative)]
  cat(mark,"missing estimates",sum(is.na(effect)),"missing q",sum(is.na(q)),"of",nrow(calls),"genes\n")
}
print(calls[,.(n=.N),by=.(RNA_increase,RNA_decrease)])

# 29no12.2  Keep the seven H3K27me3 site definitions intact ----
# A new consensus peak and an increase are separate outcomes.
# The same summit can contribute to both.
site_fields <- c("gain","loss","above","below","new_site","uncertain","untested")
selected <- raw[match(sites$landmark,landmark)]
stopifnot(identical(selected$landmark,sites$landmark),identical(selected$chrom,sites$chrom),
        all(selected$center==sites$center),sum(selected$new_site)==54L)
events <- cbind(sites[,.(landmark,chrom,center,hidden)],selected[,..site_fields])
print(table(events$gain,events$new_site))

# 29no12.3  Count, then weight, the same events in each arm ----
# Average the four assigned weight vectors before computing
# rates. A location can have positive mass on both sides.
# The ratio interval requires strictly positive event rates
# in both arms in at least 97.5% of chromosome resamples.
weights <- results <- support <- list()
for (panel in sets) {
  label <- panel$label
  d <- if (label$population=="long") calls else events
  names_here <- names(d)[vapply(d,is.logical,TRUE)]
  w <- panel$w
  stopifnot(identical(d$landmark,panel$key))
  weights[[length(weights)+1L]] <- cbind(d,as.data.table(w),label)
  support[[length(support)+1L]] <- cbind(label,upper=sum(w[,1L]>0),lower=sum(w[,2L]>0),
                  overlap=sum(w[,1L]>0 & w[,2L]>0),excluded=sum(rowSums(w)==0))
  for (event in names_here) {
    tests <- weighted_event(d,w,as.numeric(d[[event]]),cbind(label,event=event),draws)
    results[[length(results)+1L]] <- tests$results
  }
}
rates <- rbindlist(results)
print(rates[population=="long" & rule=="genomic" & scale=="density" &
        event %in% c("RNA_increase","RNA_decrease"),
        .(event,high_all,low_all,high_events,low_events,high_fraction,low_fraction,ratio,ratio_low,ratio_high)])
write_precise(rbindlist(weights,fill=TRUE),file.path(out,"normal_matched_weights.tsv.gz"))
write_precise(rbindlist(support),file.path(out,"shared_membership.tsv"))
write_precise(rates,file.path(out,"normal_matched_events.tsv"))
cat("Saved",nrow(rates),"event rates and denominators in",out,"\n")
