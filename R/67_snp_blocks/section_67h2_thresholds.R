# 67_snp_blocks/section_67h2_thresholds.R
# Historical sensitivities. How much could the depth, switch penalty and identity criteria change?
# Unit    A window call, a candidate link or a connected set of libraries.
# Inputs  67b keys, 67g2 likelihoods, 67h assignments and the retained depth columns.
# Outputs 67_snp_blocks/earlier/{thresholds,links,penalty_by_library}.tsv and a separate union-depth branch.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67h2_thresholds.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/genetic_links.R")
source("67_snp_blocks/ancestry_models.R")
out <- "67_snp_blocks/earlier"
branch <- file.path(out,"all_union")
dir.create(branch,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
current <- readRDS("67_snp_blocks/tables/library_windows.rds")
scores <- read.delim("67_snp_blocks/from_scores/dosage_paths.tsv.gz")
fields <- c("lib","chrom","mb","shared_site_reads","reads_all_sites")
depth <- data.table::fread("../reviews/opus_audit/snp_blocks/results/windows.tsv.gz",select=fields,data.table=FALSE)
ids <- libraries$lib
stopifnot(identical(scores[fields[1:3]],depth[fields[1:3]]))
scores[fields[4:5]] <- depth[fields[4:5]]

# 1. The first screen used all informative donor sites to decide
# whether the Viterbi call was measured. This admits calls in windows
# with no shared-donor evidence. Change only the depth mask here.
early <- dosage_matrices(scores,ids,earlier=TRUE)
saveRDS(early,file.path(branch,"library_windows.rds"))
paired <- combn(seq_along(ids),2L)
old_pairs <- do.call(rbind,lapply(seq_len(ncol(paired)),function(i)
  compare_libraries(paired[1,i],paired[2,i],ids,early$confident)))
old_pairs$metadata_compatible <- metadata_match(old_pairs,libraries)
np <- reticulate::import("numpy",convert=FALSE)
order <- as.integer(reticulate::py_to_r(np$argsort(old_pairs$disc_frac_of_nonB6,kind="quicksort")))+1L
old_pairs <- old_pairs[order,]
linked <- link_animals(old_pairs,libraries,early)
old_pairs$genetic_match <- linked$genetic
selected <- consensus_by_animal(early,linked$members)
write_precise(old_pairs,file.path(branch,"pairwise_concordance.tsv"))
write_precise(linked$animals,file.path(branch,"animals.tsv"))
write_precise(data.frame(early$keys,selected$dose),file.path(branch,"animal_dosage.tsv.gz"))
saveRDS(selected,file.path(branch,"choices.rds"))
gaps <- subset(scores,chrom=="chr8" & mb>=44L & mb<=49L)
gaps$measured_before <- gaps$reads_all_sites>=20
gaps$measured_after <- gaps$shared_site_reads>=10
print(aggregate(cbind(measured_before,measured_after)~mb,gaps,sum))
write_precise(gaps,file.path(out,"transgene_gap.tsv"))

# 2. Earlier output files were overwritten. Recreate the reported
# discordance cutoffs with the final count rules held fixed, including
# a version without the metadata guard. These are not a claim to know
# the other code present in each earlier release.
current_pairs <- read.delim("67_snp_blocks/tables/pairwise_concordance.tsv")
settings <- links <- list()
for (support in c("shared","all_union")) {
  pairs <- if (support=="shared") current_pairs else old_pairs
  values <- if (support=="shared") current else early
  for (threshold in c(.02,.07,.10)) for (guard in c(FALSE,TRUE)) {
    components <- link_animals(pairs,libraries,values,threshold,guard)
    groups <- components$animals
    id <- paste(support,threshold,guard)
    settings[[id]] <- data.frame(support,threshold,guard,matches=sum(components$genetic),
       links=sum(components$kept),animals=nrow(groups),multi=sum(groups$n_libraries>1L),
       conflicts=sum(startsWith(groups$genotype,"CONFLICT")))
    links[[id]] <- data.frame(support,threshold,guard,groups)
  }
}
thresholds <- do.call(rbind,settings)
print(thresholds)
write_precise(thresholds,file.path(out,"thresholds.tsv"))
write_precise(do.call(rbind,links),file.path(out,"links.tsv"))

# 3. The 15-nat switch penalty was abandoned after seeing short
# calls in ATAC. Re-evaluate it on all 62 libraries using the retained
# donor-agnostic scores. This cannot recover earlier strain-specific states.
scores$dose15 <- NA_integer_
for (i in split(seq_len(nrow(scores)),data.table::rleid(scores$lib,scores$chrom))) {
  x <- scores[i,]
  ll <- cbind(0,x$het_vs_B6,x$het_vs_B6+x$hom_vs_het)
  scores$dose15[i] <- dosage_path(ll,15)
}
summary <- do.call(rbind,lapply(ids,function(id) {
  x <- scores[scores$lib==id,]
  one <- function(dose) {
    runs <- data.table::rleid(x$chrom,dose)
    first <- !duplicated(runs)
    sum(tabulate(runs)==1L & dose[first]>0L)
  }
  data.frame(lib=id,altered=sum(x$dose15!=x$dose),measured_altered=sum(x$dose15!=x$dose &
     x$shared_site_reads>=10),singletons15=one(x$dose15),singletons40=one(x$dose))
}))
print(summary[summary$altered>0,])
write_precise(summary,file.path(out,"penalty_by_library.tsv"))
write_precise(scores[scores$dose15!=scores$dose,],file.path(out,"penalty_windows.tsv.gz"))
cat("Saved depth, linking and switch sensitivities in",out,"\n")
