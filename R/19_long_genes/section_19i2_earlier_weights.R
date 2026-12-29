# 19_long_genes/section_19i2_earlier_weights.R
# Historical check. Can weights learned separately at two resolutions be interchanged?
# Unit    One Brd4-only or Etv1-only gene entering either contact comparison
# Inputs  19f learned weights and 19h resolution-specific eligibility
# Outputs 19_long_genes/tables/{resolution_first_check,resolution_weight_mass}.tsv
# From research/R in mariner_env run   Rscript 19_long_genes/section_19i2_earlier_weights.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "19_long_genes/tables"
weights <- function(tag) read.delim(file.path(tables,paste0(tag,"_weights.tsv.gz")))
at100 <- weights("lab100")
at25 <- weights("lab25")
support <- read.delim(file.path(tables,"resolution_support.tsv.gz"))
stopifnot(identical(at100$gid,at25$gid),identical(at100$gid,support$gid),
          identical(at100$panel,at25$panel),!anyDuplicated(at100$gid))

# 19i2.1  Do the two 100 kb groups cover the full 25 kb population?
# The initial equality check indexed the 25 kb fit by the selected
# 100 kb genes. That operation can hide genes entering at 25 kb.
joined <- support %>%
  select(gid,name,chrom,panel,lab100_main,lab25_main,lab100_map_fraction,lab25_map_fraction) %>%
  mutate(selected100=at100$primary!=0,selected25=at25$primary!=0,
         external100=at100$external,external25=at25$external) %>%
  filter(selected100 | selected25)
stopifnot(all(joined$lab100_main==joined$selected100),all(joined$lab25_main==joined$selected25),
          all(joined$panel %in% c("Brd","Etv")))
additional <- filter(joined,!selected100 & selected25)
print(additional[c("gid","name","panel","lab100_map_fraction","lab25_map_fraction")])

# 19i2.2  Apply the actual earlier equality test to the shared genes
# The expected vector was the 100 kb fit. Its absolute magnitude
# multiplies the original relative allowance of 10^-7.
checked <- joined %>%
  mutate(both=selected100 & selected25,delta=external25-external100,
    relative=ifelse(both,abs(delta/external100),NA_real_),
    failed_original=ifelse(both,abs(delta)>1e-8+1e-7*abs(external100),NA))
print(checked[which.max(checked$relative),])
print(table(checked$panel,checked$failed_original,useNA="always"))
write_precise(checked,file.path(tables,"resolution_first_check.tsv"))

# 19i2.3  How much of each arm would disappear by taking the shared rows?
# A genuine contrast has mass +1 on Brd4 and −1 on Etv1. The corrected
# flanking comparison in 19i keeps the same 100 kb weights and then
# renormalizes within each arm after removing unsupported flanks.
mass <- checked %>% group_by(panel) %>% summarise(
  genes100=sum(selected100),genes25=sum(selected25),shared_genes=sum(both),
  mass100=sum(external100),mass25=sum(external25),
  included_25=sum(external25[both]),omitted_25=sum(external25[!both]),
  changed=sum(failed_original,na.rm=TRUE),.groups="drop")
stopifnot(all(abs(mass$mass25-mass$included_25-mass$omitted_25)<1e-12),
          all(mass$shared_genes==mass$genes100))
print(mass)
write_precise(mass,file.path(tables,"resolution_weight_mass.tsv"))
cat("Saved the wider eligibility set and first comparison in",tables,"\n")
