# 97_chromatin_discussion/section_97c02_other_marks.R
# Does the plotting scale move a mutant track in the same direction for every mark?
# Unit    One plotted library, with either matched collection dates or a pooled comparison.
# Inputs  24r–w measured track totals under the labeled run memberships, and the earlier control-scale examples.
# Outputs tables/mark_libraries.tsv, date_means.tsv, mark_offsets.tsv and three separate illustrative tables.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c02_other_marks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source_file <- "24_offsets/tables/corrected/p99.tsv"
tracks <- read.delim(source_file)
date_matched <- c("adult_ub","adult_ac","adult_me3")
pooled <- c("adult_z","adult_zub","adult_k36me3","gst_adult_all16")
labels <- data.frame(set_id=c(date_matched,pooled),
       mark_name=c("H2AK119ub","H3K27ac","H3K27me3","H2A.Z","H2A.Zub","H3K36me3","MeCP2-GST"))
selected <- tracks %>% filter(layer=="plotted",set_id %in% labels$set_id) %>%
    select(set_id,track,condition,batch,membership,T_read,p99_lab_rule,role) %>%
    left_join(labels,by="set_id",relationship="many-to-one")
stopifnot(!anyDuplicated(selected$track),all(selected$T_read>0),!anyNA(selected$mark_name))

# 1. Audit arithmetic uses a ratio of mean integrated intensities.
# Rows for the two earlier GST dates and the later pair enter as
# sixteen libraries in one run. Check the composition explicitly.
ac <- filter(selected,set_id=="adult_ac")
print(ac[c("batch","track","condition","T_read")])
print(table(selected$mark_name,selected$condition))
one <- filter(ac,batch=="2024-01-03")
print(log2(mean(one$T_read[one$condition=="mut"])/mean(one$T_read[one$condition=="ctrl"])))

# 2. For the first three marks each matched date contributes once.
# For the remaining marks keep the pooled summary used in the
# discussion. Missing collection labels cannot create new pairs.
offsets <- function(rows) {
  rows %>% summarise(n_ctrl=sum(condition=="ctrl"),n_mut=sum(condition=="mut"),
       ctrl=mean(T_read[condition=="ctrl"]),mut=mean(T_read[condition=="mut"]),
       log2_offset=log2(mut/ctrl),.groups="drop")
}
dates <- selected %>% filter(set_id %in% date_matched) %>%
    group_by(set_id,batch) %>% offsets()
stopifnot(all(dates$n_ctrl>0 & dates$n_mut>0))
average <- dates %>% group_by(set_id) %>%
    summarise(dates=n(),date_mean=mean(log2_offset),.groups="drop")
summary <- selected %>% group_by(set_id) %>% offsets() %>%
    rename(pooled=log2_offset)
marks <- left_join(labels,summary,by="set_id",relationship="one-to-one") %>%
    left_join(average,by="set_id",relationship="one-to-one") %>%
    mutate(method=ifelse(set_id %in% date_matched,"mean over dates","pooled"),
           offset=ifelse(set_id %in% date_matched,date_mean,pooled),
           percent=100*(2^offset-1))
print(marks[c("mark_name","n_ctrl","n_mut","method","offset","percent")])
# This sign describes how the common scale would move an observed
# change at Iqsec3, conditional on use of these tracks. It does not
# measure local chromatin at the gene.
conditional <- marks %>% filter(set_id %in% date_matched) %>%
   transmute(mark_name,offset,reported_direction=ifelse(set_id=="adult_ac","gain","loss"),
             moves_in_reported_direction=sign(offset)==ifelse(reported_direction=="gain",1,-1))
print(conditional)
write_precise(selected,file.path(out,"mark_libraries.tsv"))
write_precise(dates,file.path(out,"date_means.tsv"))
write_precise(marks,file.path(out,"mark_offsets.tsv"))
write_precise(conditional,file.path(out,"iqsec3_scale_direction.tsv"))

# 3. Recreate the three numerical illustrations separately from
# measured data. These arbitrary units do not estimate a per-nucleus
# amount. In the first example the upper percentile rises by 20%.
percentile_increase <- .2
toy <- data.frame(region=c("unchanged","gained","depleted"),
                  control=100,mutant=c(100,150,80)) %>%
    mutate(rescaled_mutant=mutant/(1+percentile_increase),
           initial_percent=100*(mutant/control-1),
           apparent_percent=100*(rescaled_mutant/control-1))
print(toy)
# No class sizes were specified in the second example. A genome-wide
# weighted mean cannot be recovered from these three values alone.
heterogeneity <- data.frame(region=c("strong Polycomb","ordinary Polycomb","other"),
                            control=c(100,20,10),mutant=c(75,20,10)) %>%
     mutate(percent=100*(mutant/control-1))
specificity <- data.frame(genotype=c("control","mutant"),domain=100,active=c(10,40)) %>%
     mutate(ratio=domain/active,relative_percent=100*(ratio/ratio[genotype=="control"]-1))
print(specificity)
write_precise(toy,file.path(out,"example_percentile.tsv"))
write_precise(heterogeneity,file.path(out,"example_populations.tsv"))
write_precise(specificity,file.path(out,"example_enrichment.tsv"))
cat("Saved mark totals and separate numerical illustrations in",out,"\n")
