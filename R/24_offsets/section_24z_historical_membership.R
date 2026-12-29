# 24_offsets/section_24z_historical_membership.R
# Historical only. How did preliminary run classification and public
# sample numbering differ from the later audit?
# Unit is a track or one proposed normalization set.
# Inputs are the 24p registrations, 20a roster and 24r/v/w measurements.
# Outputs are tables/historical/sets_before_me3_fix.tsv, the earlier
# H3K27me3 estimates and the spread-based classification.
# Working directory is research/R
# Rscript 24_offsets/section_24z_historical_membership.R

library(data.table)
setDTthreads(1L)
source("24_offsets/set_offsets.R")
root <- "24_offsets/tables"
out <- file.path(root,"historical")
dir.create(out,showWarnings=FALSE)
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character")
sets <- fread(file.path(root,"sets.tsv"),colClasses="character",na.strings="NA")
effects <- fread(file.path(root,"offsets.tsv"),colClasses=list(character="batch"))
summary <- fread(file.path(root,"summary_by_set.tsv"),colClasses=list(character="p99_values"))
rules <- fread(file.path(root,"rule_diagnostics.tsv"))

# 24z.1  Restore the first number-based public labels ----
# This changes which date each track represents. Membership in the
# normalization run is unaffected. Keep the new and earlier labels apart.
early <- copy(sets)
initial <- early[set_id=="adult_me3"]
initial[,sample:=paste0("H3K27me3Late",ifelse(condition=="ctrl","Ctrl","Mut"),replicate)]
initial[,date:=public$collection_date[match(sample,public$public_name)]]
early[initial,on="track",`:=`(batch=i.date,batch_source=paste0("public_metadata:",i.sample))]
write_precise(early,file.path(out,"sets_before_me3_fix.tsv"))
panel <- read_panel(file.path(root,"measurements/adult_me3.tsv"))
panel[initial,on="track",batch:=i.date]
write_precise(panel,file.path(out,"adult_me3.before_numbering_fix.tsv"))
panel[,`:=`(layer=which,stage="adult",mark="me3")]
before <- offset_table(panel)
after <- effects[set_id=="adult_me3" & membership=="own"]
difference <- merge(before[,.(batch,scheme,initial=log2_offset)],
                    after[,.(batch,scheme,corrected=log2_offset)],by=c("scheme","batch"),all=TRUE)
difference[,change:=corrected-initial]
print(difference)
write_precise(difference,file.path(out,"registration_effects.tsv"))

# 24z.2  Restore the superseded summary ----
# Define identity by maximum/minimum minus one below 0.01. The earlier
# table labeled every input residual RPKM even for previously scaled ub
# inputs. In the final report only the last step can be isolated there.
combined <- rules[summary,on=.(set_id,membership)]
old <- combined[,.(set_id,membership,n_ctrl,n_mut,p99_min,p99_max,rel_spread,identical_p99,
                offset_pooled,offset_paired_mean,offset_primary_pooled,offset_run_paired_mean,
                per_batch,per_run,rpkm_residual_pooled=base_offset_pooled,
                percentile_term_pooled=plotted_minus_base_pooled)]
print(combined[identical_p99!=same_rounded,.(set_id,p99_min,p99_max,rel_spread,identical_p99,same_rounded)])
write_precise(old,file.path(out,"spread_summary.tsv"))
cat("Saved the historical membership and classification in",out,"\n")

