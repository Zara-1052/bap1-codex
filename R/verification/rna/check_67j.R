# From research/R after replay_67_effects.py   Rscript verification/rna/check_67j.R
source("verification/rna/snp_checks.R")
linked <- "verification/rna/iterations/67_effects"
checks <- list()
for (name in c("cohort_imbalance_runs.tsv","genotype_associated_intervals.tsv",
               "genes_in_interval_full.tsv","genes_in_interval_core.tsv",
               "de_genes_in_interval_adult_full.tsv","de_genes_in_interval_adult_core.tsv",
               "de_genes_in_interval_p12_full.tsv","de_genes_in_interval_p12_core.tsv",
               "rna_de_enrichment_in_interval.tsv","ub_diffbind_peaks_in_interval.tsv","rna_de_recount.tsv",
               "ub_core_peaks.tsv","ub_diffbind_window_shares.tsv.gz")) {
  x <- read67(name)
  y <- read67(name,linked)
  x <- x[names(y)]
  checks[[name]] <- compare_sheet(x,y,paste(name,"precise"),atol=1e-11,rtol=1e-11)
  destination <- if (name %in% c("rna_de_recount.tsv","ub_core_peaks.tsv","ub_diffbind_window_shares.tsv.gz"))
    review67 else reference67
  checks[[paste0(name," released")]] <- release67(name,x,destination,digits=if (name=="ub_core_peaks.tsv") 5L else 4L)
}
draws <- read67("matched_windows.tsv.gz")
same <- read67("draws.tsv.gz",linked)
checks$draws <- compare_sheet(draws,same,"genome resampling",atol=0,rtol=0)
summary <- read67("peak_resampling.tsv")
logs <- file.path(audit,"verify/logs")
source <- tail(readLines(file.path(logs,"diffbind_share.log")),4)
text <- with(summary,sprintf(paste0("chr8:%d-%d: up %d/%d tested peaks = %.3f; genome outside chr8:30-72 %d/%d = %.3f; ",
    "count-matched windows: mean %.3f, 2.5-97.5%% %.3f-%.3f, P(sim >= obs) %.4f"),
    lo,hi,up,n,share,reference_up,reference_n,reference_share,mean,lower,upper,p))
stopifnot(identical(text,source))
regions <- subset(read67("peak_definitions.tsv"),policy=="supplied")
lines <- tail(readLines(file.path(logs,"diffbind_recount.log")),3)
for (i in 1:3) {
  x <- regions[((i-1L)*3L+1L):(i*3L),]
  text <- with(x,sprintf("%s: inside %d (%.2f/Mb; overlap rule %d) outside %d (%.2f/Mb)",
                        peaks,n_inside,per_mb_inside,overlap,n_outside,per_mb_assembly))
  stopifnot(endsWith(lines[i],paste(text,collapse=" | ")))
}
changed <- read67("ub_peak_boundary_effects.tsv")
print(subset(changed,group=="mutant_minus_all_controls"))
cat("Changed memberships",sum(read67("ub_core_multiplicity.tsv")$added),"\n")
stopifnot(nrow(read67("changed_peak_bins.tsv"))==0L)
write_checks(do.call(rbind,checks),"verification/rna/67j.tsv")
