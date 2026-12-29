# 67_snp_blocks/section_67h_animals.R
# Which apparent replicate libraries carry the same genetic fingerprint?
# Unit    A jointly confident library pair, then one putative animal per 1 Mb window.
# Inputs  67b metadata, 67g2 inferred dosage and retained likelihood and depth fields.
# Outputs 67_snp_blocks/tables/{animals,pairwise_concordance}.tsv, animal_dosage.tsv.gz and choices.rds.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67h_animals.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/genetic_links.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
input <- Sys.getenv("SNP_WINDOW_INPUT","")
data.table::setDTthreads(1L)

# 1. The default retained-score route reconstructs the calls from the
# two log-likelihood differences in 67g2. Coverage and reliability are
# separate decisions. The full-site alternative reads the 67g export.
if (nzchar(input)) {
  windows <- read.delim(file.path(input,"windows.tsv.gz"),na.strings=c("NA",""))
} else {
  windows <- read.delim("67_snp_blocks/from_scores/dosage_paths.tsv.gz")
  fields <- c("lib","chrom","mb","shared_site_reads","reads_all_sites")
  retained <- data.table::fread("../reviews/opus_audit/snp_blocks/results/windows.tsv.gz",
                                 select=fields,data.table=FALSE)
  stopifnot(identical(windows$lib,retained$lib),identical(windows$chrom,retained$chrom),
            identical(windows$mb,retained$mb))
  windows[fields[4:5]] <- retained[fields[4:5]]
}
ids <- libraries$lib
current <- dosage_matrices(windows,ids)
print(head(current$dose[,1:6]))
cat(nrow(current$dose),"measured and",nrow(current$confident),"confident coordinates in any library\n")
saveRDS(current,file.path(out,"library_windows.rds"))

# 2. Follow the pair linking the recorded Cre-positive control in
# chapter 63 to a separate RNA assay, then inspect all candidate links.
a <- match("H2AK119ubLateCtrl3",ids)
b <- match("RNAseqLateCtrl6",ids)
print(compare_libraries(a,b,ids,current$confident))
all_pairs <- combn(seq_along(ids),2L)
pairs <- do.call(rbind,lapply(seq_len(ncol(all_pairs)),function(i)
  compare_libraries(all_pairs[1,i],all_pairs[2,i],ids,current$confident)))
# Preserve the tie order of the historical discordance table. Membership
# comes from the thresholds below, so equal-valued pairs need not be split.
np <- reticulate::import("numpy",convert=FALSE)
index <- as.integer(reticulate::py_to_r(np$argsort(pairs$disc_frac_of_nonB6,kind="quicksort")))+1L
pairs <- pairs[index,]
pairs$metadata_compatible <- metadata_match(pairs,libraries)
linked <- link_animals(pairs,libraries,current)
pairs$genetic_match <- linked$genetic
print(pairs[pairs$genetic_match,c("lib1","lib2","dose_discordant","nonB6_either","metadata_compatible")])
print(subset(linked$animals,n_libraries>1))
write_precise(pairs,file.path(out,"pairwise_concordance.tsv"))
write_precise(linked$animals,file.path(out,"animals.tsv"))
saveRDS(linked$members,file.path(out,"members.rds"))

# 3. Use the deepest measured library, not a weighted average. Keep
# the selected donor and all ties so the membership is inspectable.
selected <- consensus_by_animal(current,linked$members)
print(table(linked$animals$genotype))
cat(sum(selected$tied),"ties broken by library order\n")
saveRDS(selected,file.path(out,"choices.rds"))
write_precise(data.frame(current$keys,selected$dose),file.path(out,"animal_dosage.tsv.gz"))
cat("Saved",nrow(pairs),"library comparisons and",nrow(linked$animals),"putative animals to",out,"\n")
