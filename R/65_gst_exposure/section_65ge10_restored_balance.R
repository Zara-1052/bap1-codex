# 65_gst_exposure/section_65ge10_restored_balance.R
# Is an excess of joint component calls visible after balancing the restored gene intervals?
# Unit    An autosomal gene with an assigned overlapping GST measurement.
# Inputs  65ge09 assignments and updated 09c joint decisions.
# Outputs 65_gst_exposure/tables/{gst_confirmed.tsv,restored_omissions.tsv,
#         restored_strata.tsv.gz,restored_common.tsv.gz,restored_effects.tsv}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge10_restored_balance.R

source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/opportunity.R")
source("65_gst_exposure/local_effects.R")
records <- read_local("restored_assignments.rds")
d <- subset(records,any_local_new)
base <- c("n_local_clean","width_bp")
variants <- list(all=character(),original=c(base,"num_contexts"),
                 restored=c(base,"corrected_sites"))

# 1. The original region count and the restored CpG count are
# alternative measures of opportunity. Keep both. Only the restored
# measure includes an eligible forward C on the terminal base.
primary <- estimate_joint(d,"gain_local_new","new_joint",variants$restored)
print(primary$effect)
print(head(subset(primary$members,!included)))
print(head(subset(primary$tables,omitted=="none" & active)))
checks <- list(all=estimate_joint(d,"gain_local_new","new_joint",variants$all),
             original=estimate_joint(d,"gain_local_new","new_joint",variants$original),
             restored=primary)
estimates <- do.call(rbind,lapply(checks,"[[","effect"))
result <- data.frame(method=ifelse(estimates$strata=="none","all",estimates$strata),
           n_bins=estimates$n_strata,gain_joint=estimates$gain_coord,gain_n=estimates$n_gain,
           rest_joint=estimates$rest_coord,rest_n=estimates$n_rest,percent_gain=estimates$pct_gain,
           percent_rest=estimates$pct_rest,difference=estimates$gap_pp,low=estimates$lo,high=estimates$hi,
           odds=estimates$mh_or,odds_low=estimates$mh_lo,odds_high=estimates$mh_hi)
print(result)
write_precise(result,file.path(local_tables,"gst_confirmed.tsv"))
write_precise(do.call(rbind,lapply(checks,"[[","summary")),file.path(local_tables,"restored_omissions.tsv"))
collect <- function(field) do.call(rbind,lapply(names(checks),function(version)
      data.frame(version,checks[[version]][[field]])))
write_precise(collect("tables"),file.path(local_tables,"restored_strata.tsv.gz"))
write_precise(collect("members"),file.path(local_tables,"restored_common.tsv.gz"))

# 2. Verify the common-odds calculation on the updated records with
# base R as in 65ge06. The genomic limits above come from chromosome
# deletions. They can differ from conventional Mantel–Haenszel limits.
ix <- primary$members$included
cells <- with(primary$members,table(gain[ix],joint[ix],bin[ix]))
test <- mantelhaen.test(cells,correct=FALSE)
stopifnot(abs(unname(test$estimate)-primary$effect$mh_or)<1e-12)
print(test)
write_precise(data.frame(OR=unname(test$estimate),lo=test$conf.int[1],hi=test$conf.int[2],
    chi_sq=unname(test$statistic),p=test$p.value),file.path(local_tables,"restored_mantel.tsv"))

# 3. Does the continuous excess involve 5mCG and 5hmCG equally?
# Keep the threshold-free estimates on the same restored genes.
effects <- lapply(c("mc_delta","hmc_delta","modc_delta"),function(mark)
   effect_size(d,"gain_local_new",mark))
summary <- do.call(rbind,lapply(effects,"[[","summary"))
print(summary)
write_precise(summary,file.path(local_tables,"restored_effects.tsv"))
write_precise(do.call(rbind,lapply(effects,"[[","omitted")),
              file.path(local_tables,"restored_effect_omissions.tsv"))
cat("Saved the three balanced comparisons and all updated magnitudes in",local_tables,"\n")
