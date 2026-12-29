# 34_regional/section_34q2_rna_features.R
# Does fragment coverage agree with RNA from a gene in the same 25 kb interval?
# Unit  a 25 kb bin, with one or more overlapping genes and one nearest gene
# Inputs  34c local and neighboring coverage, 34q1 populations, 03a all and coding genes
# Outputs  34_regional/tables/rna25.rds, rna_gene_agreement.tsv, rna_gene_map.rds,
#          historical_rna_flags.rds and rna_exclusions.tsv
# Working directory  research/R. Rscript 34_regional/section_34q2_rna_features.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/gene_bins.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "34_regional/tables"
d <- readRDS(file.path(out,"rna25_coverage_ordered.rds"))
populations <- readRDS(file.path(out,"rna_populations.rds"))
coding <- fread("03_regions/tables/genes.tsv.gz")[gene_type == "protein_coding"]
annotation <- fread("03_regions/tables/all_genes.tsv.gz")
keys <- d[, ..bed_keys]
stopifnot(!anyDuplicated(keys), nrow(annotation) > 2L * nrow(coding))

# 34q2.1  Assign gene-body and nearest-start RNA to one bin ---------------
# Compare the two assignments in a region spanning Kirrel3. Within a
# panel, gene indices point to its own table of eligible genes.
adult <- gene_scores(keys,populations$te,"te")
hits <- adult$overlaps[gene %in% which(adult$genes$name == "Kirrel3")]
if (nrow(hits)) {
    i <- hits$bin[1L]
    print(cbind(d[i, .(chrom,start,end,cov_count,cov_change)],adult$scores[i]))
    print(adult$genes[adult$overlaps[bin == i,gene], .(name,ensembl,effect,expression,change)])
    print(adult$genes[adult$nearest$gene[i], .(name,ensembl,tss)])
}
maps <- list(te = adult)
for (label in c("wb","p12","dev")) maps[[label]] <- gene_scores(keys,populations[[label]],label)
for (panel in names(maps)) {
    assignment <- maps[[panel]]
    cat(panel,nrow(assignment$overlaps),"overlaps,",sum(assignment$nearest$equal_distance),
        "equal distances and",sum(assignment$nearest$duplicate_tss),"nearest duplicate starts\n")
    d <- cbind(d,assignment$scores)
    maps[[panel]]$scores <- NULL
}

# 34q2.2  Distinguish intergenic bins under the full and coding catalogs --
# The initial analysis used the coding table twice. The next release
# queried all 51,169 autosomal gene spans for the 'all genes' definition.
# A bin touching either padded boundary from outside remains clear.
counts <- list()
historical <- copy(keys)
for (label in c("all","coding")) {
    x <- if (label == "all") annotation else coding
    for (kb in c(0L,25L,50L,100L)) {
        padding <- kb * 1000L
        ranges <- x[, .(chrom,start = pmax(0L,start - padding),end = end + padding)]
        clear <- !overlaps_bed(keys,ranges)
        field <- paste("clear",label,kb,sep = "_")
        d[, (field) := clear]
        if (label == "coding") {
            historical[, (field) := clear]
            historical[, (paste0("clear_all_",kb)) := clear]
        }
        counts[[field]] <- data.table(universe = label,padding_kb = kb,genes = nrow(x),
                                      eligible = sum(clear),excluded = sum(!clear))
    }
}
support <- rbindlist(counts)
support[, historical_eligible := vapply(padding_kb,function(k) sum(historical[[paste0("clear_all_",k)]]),0)]
support[, removed := historical_eligible - eligible]
print(support)
fwrite(support,file.path(out,"rna_exclusions.tsv"),sep = "\t")
saveRDS(historical,file.path(out,"historical_rna_flags.rds"))

# 34q2.3  A stricter definition allows an internal comparison in one gene
# A bin must lie wholly inside one coding gene, with no partial overlap
# of any other coding gene. Measure position from the first transcribed
# base to the midpoint in units of the annotated gene-body length.
links <- GenomicRanges::findOverlaps(as_bed_ranges(keys),as_bed_ranges(coding),ignore.strand = TRUE)
i <- S4Vectors::queryHits(links)
j <- S4Vectors::subjectHits(links)
only <- tabulate(i,nrow(keys))[i] == 1L
inside <- keys$start[i] >= coding$start[j] & keys$end[i] <= coding$end[j]
use <- only & inside
selection <- data.table(bin = i,gene = coding$ensembl[j],only,inside,selected = use)
d[, c("single","position") := .(NA_character_, NA_real_)]
d[i[use], single := coding$ensembl[j[use]]]
relative_position <- abs(keys$start[i] + 12500L - coding$tss[j]) / (coding$end[j] - coding$start[j])
d[i[use], position := relative_position[use]]
cat(sum(use),"fully contained bins in",uniqueN(d$single,na.rm = TRUE),"coding genes\n")
stopifnot(identical(is.na(d$position),is.na(d$single)),all(d$position[!is.na(d$position)] > 0 & d$position[!is.na(d$position)] < 1))

# 34q2.4  Check directional agreement at increasing coverage -------------
# In each panel take only bins covered completely by one eligible RNA
# gene. Compare the TMM difference to the unshrunk gene fold and the
# ratio of mean CPMs to the abundance-shrunken change.
comparisons <- list()
for (label in c("te","wb")) {
    one_locus <- d[[paste0(label,"_den")]] == 1 & d[[paste0(label,"_n")]] == 1
    for (depth in c(0L,100L,500L)) {
        x <- d[one_locus & d$cov_count >= depth]
        comparisons[[paste(label,depth)]] <- data.table(annotation = label,count_threshold = depth,bins = nrow(x),
            rho_tmm_vs_fold = cor(x$cov_change,x[[paste0(label,"_raw")]],method = "spearman"),
            rho_means_vs_shrunken = cor(x$cov_logfold,x[[paste0(label,"_best")]],method = "spearman"))
    }
}
agreement <- rbindlist(comparisons)
print(agreement)
write_precise(agreement,file.path(out,"rna_gene_agreement.tsv"))
saveRDS(list(keys = keys, panels = maps, coding = selection),file.path(out,"rna_gene_map.rds"))
saveRDS(d,file.path(out,"rna25.rds"))
cat("Saved RNA measurements, overlaps and positional eligibility in",out,"\n")
