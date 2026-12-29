# 39_contact_reviews/section_39i2_genotype_contrasts.R
# Is the mutant difference greater at distant contacts or at the strongest sites?
# Unit  an age-specific mutant minus control contrast over independent libraries
# Inputs  39i1 log ratios and genomic omissions
# Outputs  39_contact_reviews/tables/{contrasts.tsv,main.tsv,preference.tsv,
#          omit_chromosome.tsv.gz,panel_comparisons.rds}
# Working directory  research/R. Rscript 39_contact_reviews/section_39i2_genotype_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
values <- readRDS(file.path(out,"library_omissions.rds"))
keys <- c("sample","panel","scheme","band","omit")
long <- melt(values, id.vars = keys, measure.vars = measures, variable.name = "metric",
             variable.factor = FALSE, value.name = "value")

# 39i2.1  Contrast two quantities within the very same library -------------
# A short-to-long shift subtracts two log₂ ratios, retaining the source
# selection. A strong-versus-ordinary shift holds the distance fixed.
# Require one matching denominator per numerator.
difference <- function(first, second, by, panel, band) {
    stopifnot(!anyDuplicated(first, by = by), !anyDuplicated(second, by = by))
    subtract <- second[first, on = by, value]
    stopifnot(length(subtract) == nrow(first), all(is.finite(subtract)))
    x <- copy(first)
    x[, value := value - subtract]
    if (!is.null(panel)) set(x,j = "panel",value = panel)
    if (!is.null(band)) set(x,j = "band",value = band)
    x
}
derived <- list(all = long)
for (distance in c("long","trans")) {
    key <- paste0("short_minus_",distance)
    derived[[key]] <- difference(long[band == "short"],long[band == distance],
              c("sample","scheme","metric","omit","panel"),NULL,key)
}
for (choice in c("ordinary","ac_top","next05_2","ac_ordinary")) {
    initial <- if (choice == "ac_ordinary") "ordinary" else "hub"
    key <- paste(initial,"minus",choice,sep = "_")
    derived[[key]] <- difference(long[panel == initial],long[panel == choice],
                  c("sample","scheme","metric","omit","band"),key,NULL)
}
comparisons <- rbindlist(derived)
stopifnot(!anyDuplicated(comparisons, by = c(keys,"metric")))
wide <- dcast(comparisons,panel+band+scheme+metric+omit ~ sample,value.var = "value")
example <- wide[panel == "hub" & band == "trans" & scheme == "balanced" &
                metric == "preference" & omit == "none"]
print(example[, ..review_samples])
print(review_changes)

# 39i2.2  Use three observed libraries per age and genotype ----------------
# The adult-minus-P13 interaction compares two independent cohorts.
# Enumerate the twenty within-age label assignments and compute Welch
# intervals and extrema over single-library and chromosome omissions.
estimates <- omission_comparisons(wide, c("panel","band","scheme","metric"))
results <- estimates$effects
stopifnot(min(results$two_sided_fraction, na.rm = TRUE) >= .1)
print(results[panel == "hub" & metric == "preference" & scheme == "balanced" & band %in% bands,
              .(comparison, band, pct, pct_lo, pct_hi, two_sided_fraction)])
saveRDS(wide,file.path(out,"panel_comparisons.rds"))
write_precise(results,file.path(out,"contrasts.tsv"))
write_precise(estimates$omissions,file.path(out,"omit_chromosome.tsv.gz"))

# 39i2.3  Report the contribution from endpoint totals on the same scale -
# The change in log enrichment is the sum of the change in log preference
# and the change in log margin opportunity. The intervals refer to the
# preference contrast, which is measured directly in every library.
chosen <- c("hub","ordinary","hub_joint","hub_nohox","ac_top","ac_ordinary","hub_minus_ordinary")
focused <- results[scheme == "balanced" & panel %in% chosen &
                   band %in% c("short","long","trans","short_minus_trans")]
main <- dcast(focused,panel+band+comparison ~ metric, value.var = "delta_log2")
key <- c("panel","band","comparison")
limits <- focused[metric == "preference", .(panel, band, comparison, lo, hi, pct, pct_lo, pct_hi,
              two_sided_fraction,leave_chr_min,leave_chr_max)]
main <- merge(main,limits,by = key, sort = TRUE)
stopifnot(max(abs(main$enrichment - main$margins - main$preference)) < 1e-12)
preference <- results[scheme == "balanced" & panel %in% review_panels & metric == "preference" &
             comparison != "adult_minus_P13" & band %in% bands,
             .(panel,band,comparison,control = 2^ctrl_log2,mutant = 2^mut_log2,pct,pct_lo,pct_hi,two_sided_fraction)]
print(preference[panel == "hub"])
write_precise(main,file.path(out,"main.tsv"))
write_precise(preference,file.path(out,"preference.tsv"))
cat("Saved",nrow(results),"contact effects and every chromosome omission in",out,"\n")
