# 56_direction/section_56s_historical_failures.R
# Historical diagnostics only. Which calculation stopped at a missing column or a factor of 100?
# Unit: one granule stratum or a paired site in the first young WGBS animal.
# Inputs: 56r granule counts and estimates, 56h WGBS numerators and depths.
# Outputs: 56_direction/historical/discordant/ with the initial estimates, both stopped
# checks, per-chromosome differences and the first affected measurements.
# Working directory: research/R
# Rscript 56_direction/section_56s_historical_failures.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/within_word_odds.R")
folder <- "56_direction/historical/discordant"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
get_table <- function(suffix) read.delim(file.path(direction_tables,paste0("discordant_granule",suffix,".tsv.gz")))
raw <- get_table("_counts")
fits <- get_table("_estimates")
summary <- get_table("")

# 1. The first version saved the exposure-adjusted result as
# 'unconditional'. It then requested a field that had not been created.
# Distinguish this stopped summary from a failed cell measurement.
initial <- raw %>% mutate(oriented=100*(favored-other)/n,high_pct=100*favored/n,other_pct=100*other/n,
     mean=50*(favored+other)/n,one_fraction=one/n,
     favorable_discordance=100*high_only/(high_only+low_only),orientation_log_odds=log2(high_only/low_only),
     reference_plus=plus/n)
missing <- setdiff(discordant_outcomes,names(initial))
stopifnot(identical(missing,"favored_coordinate_is_plus"))
attempt <- tryCatch({initial[,discordant_outcomes];"success"},error=function(e) conditionMessage(e))
stopifnot(attempt!="success")
estimates <- rename(fits,unconditional=by_exposure)
summary$metric[summary$metric=="by_exposure"] <- "unconditional"
write_precise(estimates,file.path(folder,"initial_estimates.tsv.gz"))
write_precise(summary,file.path(folder,"initial_summary.tsv.gz"))
print(data.frame(missing,attempt,nonfinite=sum(!is.finite(initial$orientation_log_odds))))

# 2. The second attempt handled zero probabilities and repaired the
# label. Its granule output is complete. On WGBS the input was already
# a fraction, yet this route divided by 100 before recovering counts.
panel <- paired_panel()
study <- study_animals(panel,"WGBS")
i <- which(study$eligible & minimum_count(study$depth)>=1)
n <- study$depth[i,1,]
p <- study$rate[i,1,]
bad <- round(p*n/100)
correct <- round(p*n)
observed <- paired_calls("WGBS")[i,1,,"m"]
difference <- abs(bad/n-p/100)
failed <- difference>1e-8+1e-7*abs(p/100)
stopifnot(any(failed),all(correct==observed),max(abs(correct/n-p))<1e-8)
# Show the first failing read fraction in the original site-major order.
which_bad <- which(t(failed),arr.ind=TRUE)
loc <- head(which_bad,20)
cells <- loc[,2:1]
examples <- data.frame(site=i[cells[,1]],chrom=autosomes[panel$chrom[i[cells[,1]]]],
      position=panel$pos[i[cells[,1]]],strand=c("plus","minus")[cells[,2]],
      n=n[cells],fraction=p[cells],erroneous=bad[cells],correct=correct[cells])
audit <- data.frame(chrom=autosomes,rowsum(cbind(cells=rep(2,length(i)),
          historical_check=rowSums(failed),wrong_counts=rowSums(bad!=observed),
          changed_calls=rowSums(abs(correct-bad)),modified_reads=rowSums(correct),
          restored_check=rowSums(correct!=observed)),panel$chrom[i]))
print(head(examples))
print(colSums(audit[,-1]))
write_precise(examples,file.path(folder,"first_sites.tsv"))
write_precise(audit,file.path(folder,"unit_error.tsv"))
write_precise(data.frame(assay=c("granule","WGBS"),stage=c("orientation column","recover from rate"),
   issue=c(missing,"fraction divided by 100"),failed=c(nrow(initial),sum(failed))),
   file.path(folder,"stopped.tsv"))
cat("Two historical stopping points recorded under",folder,"\n")
