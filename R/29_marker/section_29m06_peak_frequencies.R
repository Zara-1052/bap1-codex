# 29_marker/section_29m06_peak_frequencies.R
# Do H3K27me1 increases have fewer H3K27me3, H3K27ac or H2AK119ub peaks?
# Unit    A tested autosomal interval, weighted within each comparison arm.
# Inputs  29m04 peak counts and coverage, 29m05 arm weights and 3,000 chromosome draws.
# Outputs 29_marker/tables/marker_checked_calls_{rates,means,examples}.tsv.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m06_peak_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_marker/marker_rates.R")
out <- "29_marker/tables"
d <- fread(file.path(out,"marker_recovered.tsv.gz"),na.strings="NA")
weights <- fread(file.path(out,"marker_checked_calls_weights.tsv.gz"))
support <- fread(file.path(out,"marker_checked_calls_support.tsv"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))

# 29m06.1  Trace the mutant H3K27ac comparison ----
# Count the gains once each before weighting. The adjusted comparison
# has a distinct eligible set. An overlap can be a small piece of a
# long interval, so retain the covered fraction alongside the event.
info <- support[first=="gain" & other=="other" & population=="all" & method=="context",..whole_keys]
chosen <- comparison_rows(d,weights,info)
ac <- chosen$x[,.(id,M25_gene,class,gene_bp,same_ac_mut_bp,same_ac_mut_any,same_ac_mut_fraction)]
ac[,weight:=rowSums(chosen$w)]
print(ac[M25_gene=="Reck"])
print(ac[,.(n=.N,hits=sum(same_ac_mut_any),weighted_rate=sum(weight*same_ac_mut_any),
            mean_coverage=sum(weight*same_ac_mut_fraction)),by=class])
ac_comparison <- event_rates(ac[,.(same_ac_mut_any)],chosen$case,chosen$w,chosen$x$chrom,draws)
print(ac_comparison)

# 29m06.2  Compare the other marks, alternative calls and response classes ----
# Codes 'ub', 'ub4' and 'ub6' refer to the asymmetric archive, the
# four-library version, and a six-library pilot without masks. Prefer
# 'same_ub' for common support and masking in both genotypes.
summary_tables <- marker_summary(d,weights,support,draws)
rates <- summary_tables$rates
means <- summary_tables$means
primary <- c("same_adult_mut_any","same_ac_mut_any","same_ub_mut_any",
             "same_mut_none","same_mut_all_below_10pct")
print(rates[first=="gain" & other=="other" & population=="all" &
            method %in% c("raw","context") & measure %in% primary,
            .(method,measure,events_first,events_other,rate_first,rate_other,ratio,ratio_low,ratio_high)])
write_precise(rates,file.path(out,"marker_checked_calls_rates.tsv"))
write_precise(means,file.path(out,"marker_checked_calls_means.tsv"))
write_precise(summary_tables$examples,file.path(out,"marker_checked_calls_examples.tsv"))
cat("Saved",nrow(rates),"event contrasts and",nrow(means),"coverage contrasts in",out,"\n")
