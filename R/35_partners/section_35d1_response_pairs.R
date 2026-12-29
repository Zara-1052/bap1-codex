# 35_partners/section_35d1_response_pairs.R
# Which DNA or RNA response is available independently at a center and its partner?
# Unit  one 25 kb genomic location, with two disjoint subsets for each measurement
# Inputs  34d library values, 34f regional responses, 33a exact PC1 sums,
#         32g annotated workbook genes and early control consensus boundaries
# Outputs  35_partners/tables/{responses.rds,rna_assignments.tsv.gz,
#          response_support.tsv,domains.tsv.gz,boundaries.tsv}
# Working directory  research/R. Rscript 35_partners/section_35d1_response_pairs.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/equal_distances.R")
source("34_regional/age_fields.R")
source("34_regional/block_means.R")
out <- "35_partners/tables"
d <- regional_bins()
raw <- regional_libraries(d)
genes <- readRDS("32_promoters/tables/annotated_genes.rds")[primary == TRUE]
ticks <- fread("33_compartments/tables/exact_signs.tsv.gz")
boundary_file <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
            "mariner_hi-c/tads/results/early/consensus/consensus_control.tsv")
boundaries <- fread(boundary_file)
np <- reticulate::import("numpy",convert = FALSE)
columns <- c(position_fields,"nref","ncg","genes_bp","P13_ctrl","adult_ctrl",early_pc,pc_change,ub_change,k36_change)
response <- d[, ..columns]

# 35d1.1  Compare distinct DNA batches and retain an alternative contrast
# A change at the center in batch 1 will be assessed against the two
# partner changes in batch 2. Keep the opposite comparison too. As a
# control, reverse only the male genotype difference in each batch.
for (batch in 1:2) {
    suffix <- if (batch == 1L) "" else "-B2"
    for (mark in c("fraction","total","mc","hmc")) {
        delta <- d[[paste0("adult_",mark,"_batch",batch)]]
        response[, (paste0(mark,"_b",batch)) := delta]
        if (mark %in% c("total","fraction")) {
            by_sex <- lapply(c("F","M"),function(sex) {
                tag <- paste0(sex,suffix,"_",mark)
                100 * (raw[[paste0("evoC-Bap1-mut-",tag)]] - raw[[paste0("evoC-Bap1-ctrl-",tag)]])
            })
            stopifnot(max(abs((by_sex[[1]] + by_sex[[2]])/2 - delta)) < 1e-9)
            response[, (paste0("null",mark,"_b",batch)) := (by_sex[[1]] - by_sex[[2]])/2]
        }
    }
}
print(response[1:3, .(chrom,start,total_b1,total_b2,nulltotal_b1,nulltotal_b2)])
# A second version compares the residuals after local chromatin,
# early DNA and both PC1 measurements have been used for prediction.
terms <- unique(c(current_fields,early_dna,early_pc,pc_change,ub_change,k36_change))
targets <- c("fraction_b1","fraction_b2","total_b1","total_b2")
y <- as.matrix(response[, ..targets])
predictions <- chromosome_predictions(d,list(adj = terms),y,numerical_order = "release")
response[, (paste0("resid",targets)) := as.data.table(y - predictions$adj)]

# 35d1.2  Form two RNA contrasts from nonoverlapping workbook columns -----
# The study used the reported ABC strand boundary, which is the BED end
# on the minus strand. Keep a separate first-transcribed-base sensitivity
# and list every gene whose assigned 25 kb bin changes.
rna_groups <- list(c(2L,4L,6L),c(3L,5L,9L,10L))
stopifnot(!length(intersect(rna_groups[[1]],rna_groups[[2]])))
for (i in 1:2) {
    ids <- rna_groups[[i]]
    mutant <- replicate_means(as.matrix(genes[,paste0("adult_mut",ids),with = FALSE]))
    control <- replicate_means(as.matrix(genes[,paste0("adult_ctrl",ids),with = FALSE]))
    fold <- array_from_file(np$log2(np$array((mutant + 1)/(control + 1))))
    genes[, (paste0("RNA_b",i)) := fold]
}
genes[, boundary := tss %/% 25000L * 25000L]
genes[, first_base := ifelse(strand == "+",start,end - 1L) %/% 25000L * 25000L]
print(genes[boundary != first_base, .(name,Ensembl_ID,chrom,strand,tss,boundary,first_base)])
fields <- c("RNA_b1","RNA_b2")
for (source in c("boundary","first_base")) {
    group <- regional_groups(as.matrix(genes[, ..fields]),genes[, .(chrom,start = get(source))])
    lookup <- cbind(group$key,as.data.table(group$mean),genes = group$n)
    index <- lookup[response,on = .(chrom,start),which = TRUE]
    prefix <- if (source == "boundary") "" else "first_"
    means <- lookup[index, fields, with = FALSE]
    response[, (paste0(prefix,fields)) := means]
    response[, (paste0(prefix,"rna_genes")) := lookup$genes[index]]
    genes[, (paste0(source,"_eligible")) := !is.na(response[lookup[group$index],on = .(chrom,start),which = TRUE])]
}
record <- genes[, .(name,Ensembl_ID,chrom,start,end,strand,tss,boundary,first_base,boundary_eligible,
                    first_base_eligible,RNA_b1,RNA_b2)]
write_precise(record,file.path(out,"rna_assignments.tsv.gz"))
cat(nrow(genes),"genes in",sum(is.finite(response$RNA_b1)),"measured positions\n")

# 35d1.3  Locate the physical midpoint between successive boundaries -------
# The first and last intervals on each chromosome are also eligible.
# Count boundaries strictly to the left, so an exact tie uses the lower
# interval. Preserve alternative integer PC1 assignments from 33a.
stopifnot(all(boundaries$condition == "control"), !anyDuplicated(boundaries,by = c("chr","Coordinate")))
for (ch in chromosomes) {
    edges <- sort(boundaries[chr == ch,Coordinate])
    stopifnot(length(edges) > 10L)
    response[chrom == ch, domain := findInterval(start + 12500L,edges,left.open = TRUE)]
}
exact <- ticks[response,on = position_fields]
stopifnot(!anyNA(exact$early),!anyNA(exact$adult))
response[, c("early_ticks","adult_ticks","early_delta_ticks","adult_delta_ticks") :=
        .(exact$early,exact$adult,exact$early_mut - exact$early,exact$adult_mut - exact$adult)]
fwrite(boundaries,file.path(out,"boundaries.tsv"),sep = "\t")
fwrite(response[, .(chrom,start,end,domain)],file.path(out,"domains.tsv.gz"),sep = "\t")
support <- response[, .(bins = .N, RNA = sum(is.finite(RNA_b1)), RNA_first = sum(is.finite(first_RNA_b1)),
                       domains = uniqueN(domain), low_CpG = sum(ncg < 100L)),by = chrom]
print(support)
fwrite(support,file.path(out,"response_support.tsv"),sep = "\t")
saveRDS(response,file.path(out,"responses.rds"))
cat("Saved paired responses, boundary choices and the RNA crosswalk in",out,"\n")
