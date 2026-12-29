# 29_contacts/section_29p16_reserved_margin.R
# How small an adult partner difference do the five reserved chromosomes support?
# Unit    one held-out comparison of high versus low H3K27me3 change
# Inputs  29p11 paired contrasts and 29p14 direct score contrasts
# Outputs 29_contacts/tables/ pif_margin.tsv and pif_contact_summary.tsv
# Working directory research/R
# Rscript 29_contacts/section_29p16_reserved_margin.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
margin <- 0.05
ranking <- c("me3_d","me3_a_d","me3_b_d")
reserved <- fread(file.path(out,"pif_pairs_holdout.tsv.gz"))
groups <- c("training","holdout","all")

# 29p16.1  Test the full interval against the training prediction ----
# A point estimate close to zero is compatible with a wide interval.
# Check the library and chromosome intervals separately, before rounding.
# This is the study's stated descriptive margin for adult log2 ratios.
result <- reserved[score %in% ranking & readout=="oe" & method=="ice",
    .(panel,score,n,adult_effect,adult_low,adult_high,jack_adult_low,jack_adult_high)]
result[,library_inside:=adult_low>= -margin & adult_high<=margin]
result[,chromosome_inside:=jack_adult_low>= -margin & jack_adult_high<=margin]
result[,both_inside:=library_inside & chromosome_inside]
print(result,digits=8)
write_precise(result,file.path(out,"pif_margin.tsv"))

# 29p16.2  Show the exploratory H3K27ac subset alongside the full panel ----
# A negative direct contrast compares the lower-acetylation ordering
# with the higher-trimethylation ordering on identical promoter bins.
versions <- rbindlist(setNames(lapply(groups,function(group) {
  d <- fread(file.path(out,paste0("pif_direct_",group,".tsv.gz")))
  d[score=="ac_d" & readout=="oe" & subset %in% c("all","ac"),
    .(panel,subset,indicator,n,same_choice,early_effect,adult_effect,adult_low,adult_high,
      jack_adult_low,jack_adult_high,difference,difference_low,difference_high)]
}),groups),idcol="scope")
print(versions[panel=="P7" & indicator=="ac" & subset=="ac",
       .(scope,n,early_effect,adult_effect,adult_low,adult_high,difference)])
write_precise(versions,file.path(out,"pif_contact_summary.tsv"))
cat("Saved the unrounded margin comparisons and direct contrasts in",out,"\n")
