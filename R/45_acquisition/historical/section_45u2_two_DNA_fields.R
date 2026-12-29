# 45_acquisition/historical/section_45u2_two_DNA_fields.R
# Why could a single summit have two fields named DNA?
# Unit is one RING1B summit in one early and adult screening assignment.
# Inputs are the 44l peak measurements, 45f annotations and 46k pool means.
# Outputs are historical/summit_units.tsv.gz and summit_counts.tsv.
# Working directory is research/R.
# Rscript 45_acquisition/historical/section_45u2_two_DNA_fields.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "45_acquisition/historical"
dir.create(out,showWarnings=FALSE)
screen <- readRDS("44_valleys/tables/chromatin_per_peak.rds")
annotation <- readRDS("45_acquisition/tables/summit_context.rds")
measurements <- readRDS("46_ring_dna/tables/properties.rds")
example_row <- 2L
cutoff_pp <- -5

# 1. The summit key belongs to the RING1B source panel. One peak can
# reappear across control assignments. Retain each appearance but check
# that both inputs refer to the same underlying peak every time.
key <- c("row","chrom","center")
ring <- measurements %>% mutate(index=row_number()-1L) %>% filter(panel=="ring") %>%
  select(index,all_of(key),core_adult_total_B1_d,core_adult_total_B2_d)
location <- annotation %>% select(index,chrom,center,DNA)
stopifnot(!anyDuplicated(ring[key]),!anyDuplicated(location$index),
          !anyDuplicated(screen[c(key,"early","late")]),all(screen$panel=="ring"))
unmatched <- anti_join(screen,ring,by=key)
if (nrow(unmatched)) { print(head(unmatched[key])); stop("Unknown summit") }
s <- screen %>% select(all_of(key),early,late,group,DNA,unique_H3K4me3_late_near_rate_change,
                      unique_ATAC_late_near_rate_change) %>%
    left_join(ring,by=key,relationship="many-to-one")
i <- match(s$index,location$index)
stopifnot(!anyNA(i),all(s$center==location$center[i]),all(s$chrom==location$chrom[i]))

# 2. The first join placed the two vectors side by side. Selecting DNA
# now returns a two-column object. Neither operation is a valid rule for
# deciding which column denotes a change in total modification.
original <- data.frame(DNA=s$DNA,DNA=location$DNA[i],check.names=FALSE)
fields <- which(names(original)=="DNA")
print(head(original[,fields,drop=FALSE]))
stopifnot(length(fields)==2L)
cat("Columns called DNA",length(fields),"for one proposed indicator\n")

# 3. One field is a signed mutant minus control difference, the other
# is a nonnegative distance to a RepeatMasker DNA-class element (bp).
# Recalculate the former from the batch not used for adult screening.
sites <- s %>% transmute(across(all_of(key)),early,late,group,
    held_batch=3L-late,
    difference_pp=if_else(held_batch==1L,core_adult_total_B1_d,core_adult_total_B2_d),
    repeat_distance_bp=location$DNA[i],
    down5=difference_pp<cutoff_pp,
    both_positive=unique_H3K4me3_late_near_rate_change>0 & unique_ATAC_late_near_rate_change>0,
    joint=down5 & both_positive)
stopifnot(all(sites$held_batch %in% 1:2),all(sites$repeat_distance_bp>=0),
          all(sites$difference_pp==s$DNA))
print(filter(sites,row==example_row))
counts <- sites %>% group_by(group,early,late) %>% summarise(n=n(),n_down5=sum(down5),
    n_both_positive=sum(both_positive),n_joint=sum(joint),.groups="drop")
print(counts)
cat(nrow(sites),"summit appearances from",n_distinct(sites$row),"different panel rows\n")
write_precise(sites,file.path(out,"summit_units.tsv.gz"))
write_precise(counts,file.path(out,"summit_counts.tsv"))
cat("Saved the two units and the joint decisions in",out,"\n")
