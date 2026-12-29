# 29_contacts/section_29z15_between_sites.R
# Within the same mouse or pool, do two local sites respond differently?
# Unit    a difference of two sites in one biological library
# Inputs  29z12 signal profiles, 29z13 original 4,001 bp measurements, 01 and 02 sample assignments
# Outputs 29_contacts/tables/ zic_mark_sides.tsv, zic_summit_comparison.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z15_between_sites.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_comparisons.R")
summits <- readRDS(file.path(zic_root,"zic_summit_libraries.rds"))
regions <- readRDS(file.path(zic_root,"zic_tracks.rds"))[region!="tile"]

# 29z15.1  Compare the two initially similar H2AK119ub gains ----
# H3K27me3 may distinguish these two sites even if the ubiquitin
# effects look alike. Within each track subtract the second site's
# log2(1 + signal) from the first before comparing genotypes.
roster <- primary[stage=="adult" & mark=="me3"]
roster[,block:=batch]
two <- summits[match(c("ub_295","ub_223"),region)]
values <- as.matrix(two[,roster$track,with=FALSE])
score <- log2(1+values[1,])-log2(1+values[2,])
print(roster[,.(track,condition,batch,first=values[1,],second=values[2,],score)])
print(site_change(score,roster))

# 29z15.2  Keep separate summit and fragment definitions ----
# The summit comparison used unrounded values in memory. The region
# study reread the historical text table, including shortest decimal
# representations of float32 CpG means. Repeat that file boundary.
numeric_regions <- copy(regions)
for (field in dna_fields) {
  values <- array_from_file(np$asarray(regions[[field]],dtype="float32")$astype("U"))
  values[is.na(regions[[field]])] <- NA_character_
  numeric_regions[,(field):=values]
}
regions_read <- as.data.table(reparse_decimal(numeric_regions))
site_tests <- rbindlist(lapply(seq_len(nrow(summit_comparisons)),function(i) {
  pair <- summit_comparisons[i]
  summarize_pair(summits,pair$left,pair$right,summit=TRUE)
}))
region_tests <- rbindlist(lapply(seq_len(nrow(region_comparisons)),function(i) {
  pair <- region_comparisons[i]
  summarize_pair(regions_read,pair$left,pair$right)
}))
setnames(region_tests,c("left","right","stage","scale","effect"),c("region","ref","age","measure","delta"))
setcolorder(region_tests,c("region","ref","mark","age","measure","n","ctrl","mut","delta","low","high","se","df"))
print(site_tests[left=="ub_295" & scale=="log1p",.(stage,mark,n,effect,low,high)])
print(region_tests[region=="P7_90698" & measure!="native",.(age,mark,n,delta,low,high)])
write_precise(site_tests,file.path(zic_root,"zic_summit_comparison.tsv"))
write_precise(region_tests,file.path(zic_root,"zic_mark_sides.tsv"))
cat(sprintf("Saved %d within-library summit comparisons and %d region comparisons in %s\n",
            nrow(site_tests),nrow(region_tests),zic_root))
