# 78_cortical_tet/section_78c_scanner_fields.R
# Are wild-type controls and Tet1 genotypes separable from scanner chip?
# Unit: a dye channel on one MM285 chip and sample position.
# Inputs: the local original GEO IDAT tar, 78a manifest and sample names, 78b probe sets.
# Outputs: 78_cortical_tet/tables/{scanner_records,scanner_design,chip_counts}.tsv,
# scanner_addresses.tsv.gz and intensities.rds
# Working directory: research/R
# Rscript 78_cortical_tet/section_78c_scanner_fields.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/array_inputs.R")
source("78_cortical_tet/scanner_records.R")
source("shared/precision.R")
source("shared/geo_records.R")
path <- file.path(array_input(),"idat.tar")
samples <- array_samples()
manifest <- probe_manifest()
probes <- readRDS(file.path(array_tables,"lab_probes.rds"))
cat("IDAT archive",file.size(path),"bytes",file_sha(path),"\n")

# 1. Type II probes use a single scanner address. Read the union
# once so each probe filter can be assessed on its own support.
target <- probes %>% filter(type=="II") %>% select(Probe_ID,chrom,start,historical,documented) %>%
   left_join(select(manifest,Probe_ID,address_A),by="Probe_ID",relationship="one-to-one")
stopifnot(all(target$address_A>0),!anyDuplicated(target$address_A))
print(count(target,historical,documented))
write_precise(target,file.path(array_tables,"scanner_addresses.tsv.gz"))

# 2. Each array contributes one red and one green record. These
# are two measurements at one chip position on the same array.
dyes <- read_scans(path,target$address_A,samples)
channels <- dyes$meta
stopifnot(nrow(channels)==96L,all(table(channels$tag,channels$dye)==1L))
pairs <- channels %>% distinct(gsm,tag,chip,position)
bad <- pairs %>% count(tag) %>% filter(n!=1L)
if (nrow(bad)) {print(bad);stop("Dyes disagree on chip or position")}
stopifnot(nrow(pairs)==48L,!anyDuplicated(pairs[c("chip","position")]))
write_precise(channels,file.path(array_tables,"scanner_records.tsv"))
saveRDS(dyes$intensity,file.path(array_tables,"intensities.rds"))

# 3. Retain the scanner assignment given by GEO. A chip that
# contains only KO has no within-chip WT comparison. Compare the
# bACE and BS treatment counts and inspect every physical position.
design <- pairs %>% left_join(select(samples,gsm,tag,genotype,n,assay),
                               by=c("gsm","tag"),relationship="one-to-one") %>%
          mutate(genotype=sub("HxD","Hxd",genotype))
balance <- count(design,chip,assay,genotype)
print(xtabs(n~chip+assay+genotype,balance))
for (treatment in c("BS","bACE")) {
  d <- design[design$assay==treatment, ]
  shared <- intersect(d$chip[d$genotype=="WT"],d$chip[d$genotype=="KO"])
  cat(treatment,length(shared),"chips shared by WT and KO\n")
}
write_precise(design,file.path(array_tables,"scanner_design.tsv"))
write_precise(balance,file.path(array_tables,"chip_counts.tsv"))
cat(nrow(target),"type II probes in the union of both selection rules under",array_tables,"\n")
