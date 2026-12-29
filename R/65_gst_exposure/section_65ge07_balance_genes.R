# 65_gst_exposure/section_65ge07_balance_genes.R
# Do longer genes with more chances for a peak explain the joint DNA association?
# Unit    One measured gene per GST definition, then a common stratum.
# Inputs  65ge04 labeled genes and 65ge06 independent local assignments.
# Outputs 65_gst_exposure/tables/{eligibility_count_sensitivity.tsv,
#         opportunity_omissions.tsv,opportunity_strata.tsv.gz,opportunity_members.rds}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge07_balance_genes.R

source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/opportunity.R")
d <- read_local("eligibility_analyzed.tsv.gz")
local <- read_local("local_by_ranges.tsv.gz")
stopifnot(identical(d$gene,local$gene),all(d$n_local_clean==local$n))
labels <- c("GST_nearest_gain","GST_by_position","GST_any_gain",
            "GST_local_gain","GST_local_clean_gain","GST_assigned_clean_gain")
outcomes <- c("cg_coordination","edge_opposed")
local_bins <- c("n_local_clean","width_bp","num_contexts")

# 1. Follow the stricter local comparison before adjusting. Both
# groups must have an assigned GST peak physically touching the gene.
# The outcome requires a supported gain of 5mCG and loss of 5hmCG.
sites <- gst_definition(d,"GST_local_clean_gain")
print(with(sites,table(GST_local_clean_gain,edge_opposed)))
unmatched <- balance_opportunities(sites$GST_local_clean_gain,sites$edge_opposed,
                                   rep("all",nrow(sites)))
print(unmatched$summary)

# 2. Balance interval width, measured CpGs and opportunities. These
# bins were chosen after inspecting column distributions. The mass
# of each bin is the same for both groups and some genes lose support.
example <- estimate_joint(sites,"GST_local_clean_gain","edge_opposed",local_bins)
print(example$effect)
print(head(example$members))
print(head(subset(example$tables,omitted=="none" & !active)))
print(head(example$summary))

# 3. The first study version omitted peak masks. It had 32 comparisons.
# The later version added masked definitions, local-count strata and
# pool-specific effects. Keep the earlier estimates explicitly marked.
results <- list()
for (flag in labels) {
  population <- gst_definition(d,flag)
  methods <- list(character(),"n",c("width_bp","num_contexts"),c("n","width_bp","num_contexts"))
  if (flag=="GST_local_clean_gain") methods[[5L]] <- local_bins
  for (outcome in outcomes) for (fields in methods) {
    estimate <- estimate_joint(population,flag,outcome,fields)
    id <- paste(flag,outcome,estimate$effect$strata)
    estimate$tables$id <- id
    estimate$effect$initial_version <- flag %in% labels[1:4]
    results[[id]] <- estimate
  }
}
effects <- do.call(rbind,lapply(results,"[[","effect"))
omissions <- do.call(rbind,lapply(results,"[[","summary"))
strata <- do.call(rbind,lapply(results,"[[","tables"))
print(subset(effects,outcome=="edge_opposed" & flag=="GST_local_clean_gain"))
write_precise(effects,file.path(local_tables,"eligibility_count_sensitivity.tsv"))
write_precise(omissions,file.path(local_tables,"opportunity_omissions.tsv"))
write_precise(strata,file.path(local_tables,"opportunity_strata.tsv.gz"))
saveRDS(lapply(results,"[[","members"),file.path(local_tables,"opportunity_members.rds"))
cat("Saved",nrow(effects),"comparisons and",nrow(omissions)-nrow(effects),
    "chromosome omissions in",local_tables,"\n")
