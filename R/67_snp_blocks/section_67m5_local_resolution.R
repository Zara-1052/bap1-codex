# 67_snp_blocks/section_67m5_local_resolution.R
# How close to Bap1 does shared-site dosage provide direct evidence?
# Unit    One chr14 Mb, then one adult RNA sample linked to a chromatin library.
# Inputs  67g2 dosage, retained all-site and shared-site depths, 12b deletion and 67l3 Cre counts.
# Outputs 67_snp_blocks/tables/{bap1_resolution,bap1_rna_identity,bap1_control_range}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67m5_local_resolution.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
source_file <- Sys.getenv("SNP_DEPTHS","../reviews/opus_audit/snp_blocks/results/windows.tsv.gz")
fields <- c("lib","chrom","mb","reads_all_sites","alt_all_sites","shared_site_reads")
data.table::setDTthreads(1L)
depth <- data.table::fread(source_file,select=fields,data.table=FALSE)
windows <- read.delim(Sys.getenv("SNP_DOSAGE","67_snp_blocks/from_scores/dosage_paths.tsv.gz"))
exons <- read.delim("12_splicing/tables/bap1_exon_coverage.tsv")
rna <- read.delim("12_splicing/tables/bap1_deletion_per_library.tsv")
identity <- read.delim(file.path(out,"animals.tsv"))
focus <- read.delim(file.path(out,"focus_chr8_chr14.tsv"))
flanks <- subset(read.delim(file.path(out,"bap1_flanks.tsv")),method=="alignment keys")
stopifnot(identical(windows$lib,depth$lib),identical(windows$chrom,depth$chrom),identical(windows$mb,depth$mb))

# 1. The aggregate 129 test combines two Mb. Keep those windows
# separate to see where the primary dosage method can call a state.
# The all-site totals concern variants in any classical strain,
# weighted up to ten observations per site, and are not 129-specific.
depth$dose <- windows$dose
local <- subset(depth,chrom=="chr14" & mb>=26L & mb<37L)
boundaries <- range(c(exons$start,exons$end-1L))
summary <- do.call(rbind,lapply(26:36,function(mb) {
  x <- local[local$mb==mb,]
  known <- x$shared_site_reads>=10
  data.frame(mb,contains_exon=mb %in% seq(boundaries[1]%/%1000000L,boundaries[2]%/%1000000L),
   libraries=nrow(x),all_depth=sum(x$reads_all_sites),all_alt=sum(x$alt_all_sites),
   shared_depth=sum(x$shared_site_reads),measured=sum(known),
   b6=sum(known & x$dose==0L),non_b6=sum(known & x$dose>0L))
}))
print(summary)
write_precise(summary,file.path(out,"bap1_resolution.tsv"))

# 2. One Cre-positive chromatin control and one RNA sample have a
# linked fingerprint. Recover the link by membership, then ask about
# RNA evidence for the deletion and REF observations near Bap1.
links <- strsplit(identity$libraries,",",fixed=TRUE)
animals <- rep(identity$animal,lengths(links))
lib <- unlist(links)
stopifnot(!anyDuplicated(lib))
rna$animal <- animals[match(rna$sample,lib)]
rna$ub <- vapply(rna$animal,function(id) {
  match <- lib[animals==id & startsWith(lib,"H2AK119ubLate")]
  if (length(match)>1L) stop("Multiple ub libraries in ",id)
  match[1]
},character(1))
rna$cre_pairs <- focus$cre_pairs_spike[match(rna$ub,focus$lib)]
rna$nearby_REF <- flanks$ref[match(rna$sample,flanks$lib)]
rna$nearby_nonREF <- flanks$non_reference[match(rna$sample,flanks$lib)]
rna$group <- ifelse(rna$condition=="mut","mutant",
                    ifelse(!is.na(rna$cre_pairs) & rna$cre_pairs>0,"linked Cre control","other control"))
print(subset(rna,group=="linked Cre control"))
write_precise(rna,file.path(out,"bap1_rna_identity.tsv"))

# 3. No direct Cre measurement exists for most RNA libraries.
# The comparison group includes unassayed controls. It cannot assign
# an individual animal's floxed genotype or deletion completeness.
comparison <- do.call(rbind,lapply(split(rna,rna$group),function(d)
  data.frame(group=d$group[1],libraries=nrow(d),low=min(d$floxed_vs_other_depth),
    high=max(d$floxed_vs_other_depth),junctions=sum(d$junction_5_to_13_unique_BAM_reads),
    unique_fragments=sum(d$junction_5_to_13_distinct_BAM_fragments))))
print(comparison)
write_precise(comparison,file.path(out,"bap1_control_range.tsv"))
cat("Saved locus resolution and cross-assay sample summaries in",out,"\n")
