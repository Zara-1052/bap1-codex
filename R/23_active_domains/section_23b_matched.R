# 23_active_domains/section_23b_matched.R
# Does active H3K27me3 still rise more at H2AK119ub gains after matching?
# Unit: adult H3K27me3 mutant and control pair, comparing sets of active
# segments. Uncertainty describes whole-chromosome omissions, not more mice.
# Inputs: active-segment measurements from 23a.
# Outputs: tables/matched_excess.tsv, balance.tsv, omissions.tsv, per-fit
# weights and a separate historical comparison using truncated P12 counts.
# Working directory: research/R
# Rscript 23_active_domains/section_23b_matched.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_active_domains/segment_profiles.R")
source("23_active_domains/segment_balance.R")
out <- peak_result_dir("23_active_domains","tables")
metadata <- fread(file.path(out,"library_counts.tsv"),colClasses=list(character="date"))
pair_ids <- sort(unique(metadata[assay=="H3K27me3" & stage=="adult",pair_id]))

# 23b.1  Compare an H2AK119ub gain with an active segment without a call ----
# No call is distinct from a tested, invariant peak. Determine age-matched
# starting H3K27me3 from the other dates' controls. P12 provides a second
# baseline. Neither comes from the pair supplying the measured response.
first <- read_pair(1L)
gain <- which(first$ovl==1L)
uncalled <- which(first$ovl==0L)
moments <- moment_matrix(first)
example <- matched_response(first,gain,uncalled,moments,details=TRUE)
print(example$summary)
print(example$balance)
print(head(example$weights[order(-territory_mass)]))
cat("Largest comparator weight",max(example$weights$territory_mass),"\n")

# 23b.2  Adjust within the sampled territory and inspect support ----
# For each pair repeat the comparison against unchanged H2AK119ub peaks,
# and require control H3K27ac peaks in a separate analysis. The older
# comparison uses the positive-TLEN P12 controls from 22d. Adult outcomes
# remain the same, allowing direct isolation of the P12 baseline effect.
for (prior in c(FALSE, TRUE)) {
  destination <- if (prior) file.path(out,"historical") else out
  dir.create(file.path(destination,"weights"),showWarnings=FALSE)
  estimates <- diagnostics <- omissions <- optimizer <- list()
  for (p in pair_ids) {
    d <- read_pair(p,historical=prior)
    profile <- moment_matrix(d)
    pair <- paired_ids(metadata,p)
    for (population in c("active","active_acpeak")) {
      possible <- if (population=="active") rep(TRUE,nrow(d)) else d$acbit==1L
      focal <- which(possible & d$ovl==1L)
      for (comparator in c("none","invariant")) {
        other <- which(possible & d$ovl==ifelse(comparator=="none",0L,3L))
        contrast <- paste0(population,":up-vs-",comparator)
        for (method in c("ebal","cem3")) {
          cat(format(Sys.time()),"historical",prior,"pair",p,contrast,method,"\n")
          label <- data.table(pair=p,contrast=contrast,method=method)
          key <- paste(p,population,comparator,method,sep="_")
          fit <- matched_response(d,focal,other,profile,method,details=TRUE)
          omitted <- leave_chromosome(d,focal,other,profile,method)
          estimates[[key]] <- cbind(label,date=pair$date,fit$summary,
                                     se_raw_jk=omitted$se[1],se_adj_jk=omitted$se[2])
          diagnostics[[key]] <- cbind(label,fit$balance)
          omissions[[key]] <- cbind(label,omitted$omissions)
          optimizer[[key]] <- cbind(label,first_gap=fit$initial_gap,bfgs_success=fit$bfgs_success,
                                    final_gap=fit$summary$max_std_gap,converged=fit$summary$converged)
          saveRDS(list(focal=fit$focal_ids,comparison=fit$weights),
                  file.path(destination,"weights",paste0(key,".rds")))
        }
      }
    }
  }
  table <- rbindlist(estimates)
  print(table[,.(raw=mean(excess_raw),adjusted=mean(excess_adj),min_ess=min(ess_comp),
                 kept=mean(treated_territory_kept)),by=.(contrast,method)])
  write_precise(table,file.path(destination,"matched_excess.tsv"))
  write_precise(rbindlist(diagnostics),file.path(destination,"balance.tsv"))
  write_precise(rbindlist(omissions),file.path(destination,"omissions.tsv"))
  write_precise(rbindlist(optimizer),file.path(destination,"solver.tsv"))
}

# 23b.3  Report consequences of using both signs of TLEN in the P12 baseline ----
old <- fread(file.path(out,"historical/matched_excess.tsv"))
new <- fread(file.path(out,"matched_excess.tsv"))
change <- merge(old,new,by=c("pair","date","contrast","method"),suffixes=c("_half","_full"))
change[, adjustment:=excess_adj_full-excess_adj_half]
change[, delta_se:=se_adj_jk_full-se_adj_jk_half]
change[, reversed:=sign(excess_adj_full)!=sign(excess_adj_half)]
print(change[,.(half=mean(excess_adj_half),full=mean(excess_adj_full),
                largest=max(abs(adjustment)),changed_sign=sum(reversed)),by=.(contrast,method)])
write_precise(change,file.path(out,"paired_correction.tsv"))
cat("Saved weighted comparisons and historical differences under",out,"\n")
