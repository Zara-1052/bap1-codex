# 29_specificity/historical/section_29sp20_earlier_checks.R
# Which missing inputs stopped the early H3K36 comparisons, and which warning had no effect?
# Unit    One interval, library, gene identifier or candidate control track.
# Inputs  29sp04, 05, 09 and 11, 29gt05–06, 29b9, 29j and the retained mouse gene_info file.
# Outputs 29_specificity/historical/ with the earlier and corrected decisions.
# Run from research/R in mariner_env for the historical review only
# Rscript 29_specificity/historical/section_29sp20_earlier_checks.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
source("shared/precision.R")
out <- "29_specificity/historical"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
gene_info <- file.path(work,"retained/rna/reference/Mus_musculus_gene_info.gz")

# 1. The earlier program requested "held" from the compact joint
# table after producing its four gene and reference diagnostics.
# Recreate the missing assignment from the reserved chromosomes.
joint <- fread("29_joint/tables/joint_sites_all.tsv.gz")
missing <- setdiff(c("landmark","chrom","center","relative_new","cross","early",
                     "k36","ref_mut","ref_ctrl","held"),names(joint))
print(missing)
stopifnot(identical(missing,"held"))
chromosomes <- joint[,.(landmark,chrom,center,held=chrom %in% heldout)]
print(chromosomes[,.N,by=held])
write_precise(chromosomes,file.path(out,"held_chromosomes.tsv"))

# 2. The TRAP preparation assumed the full annotation consisted of
# taxon 10090. Inspect the rows that violate this before matching
# any numeric GeneID to Ensembl. 29gt01 applies the corrected filter.
info <- fread(gene_info,select=c("#tax_id","GeneID","Symbol","dbXrefs"),quote="")
setnames(info,"#tax_id","taxon")
counts <- fread(file.path(work,"retained/polycomb/specificity/GSE223486_RNAseq_counts.csv.gz"),
                select="geneID")
stopifnot(!anyDuplicated(counts$geneID))
other_taxa <- info[taxon!=10090L]
other_taxa[,present_in_counts:=GeneID %in% counts$geneID]
print(info[,.N,by=taxon])
print(head(other_taxa[,.(taxon,GeneID,Symbol,present_in_counts)]))
stopifnot(nrow(other_taxa)>0L,all(info[taxon==10090L,taxon]==10090L))
write_precise(other_taxa,file.path(out,"other_taxa.tsv"))

# 3. In 29sp15, a K27 half distinguishes low from high ratios.
# Its opposite half measures the result. Compare the latter with
# each stored calibration index. The original check incorrectly
# looked up the selection half and stopped on the first six values.
windows <- readRDS(file.path(specific_root,"public_windows.rds"))
reference <- windows[region=="reference" & clean & !overlaps_ub]
public <- fread(file.path(public_root,"matlik_pairs.tsv"))[stage=="P21",ip]
p21 <- rowMeans(reference[,..public])
use <- reference$quiet & p21>=quantile(p21[reference$quiet],.9)
empirical <- fread(file.path(specific_root,"specificity_empirical.tsv"))[mark=="k36me3"]
halves <- list(1:2,3:4)
check <- list()
for (genotype in c("ctrl","mut")) for (selection in 0:1) {
  x <- lab_values(reference,"k36me3",genotype)
  h <- lab_values(reference,"me3",genotype)
  evaluation <- 1L-selection
  held_mean <- mean(rowMeans(h[use,halves[[evaluation+1L]],drop=FALSE]))
  scale <- colMeans(x[use,,drop=FALSE])/held_mean
  first <- empirical[gt==genotype & half==selection]
  revised <- empirical[gt==genotype & half==evaluation]
  stopifnot(identical(first$track,names(scale)),identical(first$track,revised$track))
  check[[length(check)+1L]] <- data.table(genotype,selection,evaluation,
          track=first$track,intervals=sum(use),measured=scale,
          first_expected=first$upper,revised_expected=revised$upper)
}
calibration <- rbindlist(check)
calibration[, ':='(first_relative_error=abs(measured-first_expected)/abs(first_expected),
                    revised_relative_error=abs(measured-revised_expected)/abs(revised_expected))]
print(calibration[genotype=="ctrl" & selection==0L])
stopifnot(all(calibration$revised_relative_error<1e-7))
write_precise(calibration,file.path(out,"calibration_lookup.tsv"))

# 4. The RNA warning referred to sparse gene labels. Neither label
# enters the key that links intervals to the measured STAR fragments.
# Confirm the same assignment with or without the optional columns.
regions <- fread(file.path(specific_root,"laas_both_regions.tsv.gz"))
columns <- c("quiet","expressed_3","expressed_5","both","new_only","ring_only")
stopifnot(identical(names(regions)[7:8],c("ensembl","name")))
window_ids <- function(d) {
  groups <- as.matrix(d[,..columns])
  keep <- rowSums(groups)==1L
  stopifnot(!any(rowSums(groups)>1L))
  sites <- d[keep,.(chrom,start,end,key=paste(landmark,part,sep="_"),both_upper_quartile)]
  sites$group <- columns[max.col(groups[keep,,drop=FALSE],ties.method="first")]
  sites[order(chrom,start,end)]
}
all_fields <- window_ids(regions)
essential <- window_ids(regions[,!c("ensembl","name"),with=FALSE])
stopifnot(identical(all_fields,essential),!anyDuplicated(essential$key))
libraries <- fread(file.path(specific_root,"quiet_rna_counts.tsv.gz"))
ordered <- libraries[,.(n=.N,same_order=identical(key,essential$key),
                          same_group=identical(group,essential$group)),by=sample]
print(regions[,.(rows=.N,missing=sum(is.na(ensembl)),named=sum(!is.na(ensembl)))])
print(ordered)
write_precise(ordered,file.path(out,"rna_assignment.tsv"))
write_precise(essential,file.path(out,"rna_windows.tsv"))

# 5. Promoters and whole bodies had the complete track set.
# The earlier disjoint interior table lacked adult K36me2 pair 4.
# Verify that the separate 29gt05 measurements use the same tiles
# before transferring only those two columns, as in 29gt06.
original <- readRDS("29_polycomb/tables/interior/interior.rds")[definition=="disjoint"]
additional <- fread("29_gene_timing/tables/gene_interiors_k36_9g.tsv.gz")
panel <- readRDS("29_gene_timing/tables/position_profiles.rds")
genes <- panel$sites
absent <- setdiff(colnames(panel$profiles$interior),names(original))
print(absent)
stopifnot(identical(absent,paste0("adult_k36me2_",c("ctrl","mut"),"_main_4")),
          !anyDuplicated(original$ensembl),!anyDuplicated(additional$ensembl))
a <- original[match(genes$ensembl,ensembl)]
b <- additional[match(genes$ensembl,ensembl)]
recovered <- genes[,.(ensembl,name,landmark,promoter_ok,body_ok,interior_ok)]
recovered[, ':='(tiles=a$tiles,additional_tiles=b$tiles,
                 ctrl=b[[absent[1]]],mut=b[[absent[2]]])]
print(recovered[,.(all=.N,promoter=sum(promoter_ok),body=sum(body_ok),
                   interior=sum(interior_ok),shared=sum(promoter_ok & interior_ok))])
stopifnot(identical(recovered$tiles,recovered$additional_tiles))
write_precise(recovered,file.path(out,"missing_interior_pair.tsv"))
cat("Saved the effects of the five earlier definitions in",out,"\n")
