# 34_regional/section_34q1_rna_populations.R
# Which RNA measurements can be assigned to the genomic grid?
# Unit  one autosomal locus with its measured expression and signed log₂ fold change
# Inputs  10e TEtranscripts, 11 control ages and 32g locus-checked ABC workbook genes
# Outputs  34_regional/tables/rna_populations.rds, rna_candidates.tsv.gz and rna_flow.tsv
# Working directory  research/R. Rscript 34_regional/section_34q1_rna_populations.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/switch_rna.R")
source("32_promoters/contact_intervals.R")
setDTthreads(1L)
out <- "34_regional/tables"
te_path <- "10_rna/tables/adult_te_age_sex_adjusted_genes.tsv"
development_path <- "11_workbooks/tables/young_vs_adult_ctrl_genes.tsv"
te <- read_rna_table(te_path,"gene_id_unversioned")
workbook <- readRDS("32_promoters/tables/annotated_genes.rds")
development <- read_rna_table(development_path)

# 34q1.1  Keep the two adult RNA sources separate -------------------------
# The TEtranscripts estimates carry unversioned stable IDs and vM10
# coordinates. Keep autosomes with an available adjusted genotype effect.
# The published symbol-based workbook uses the vM25 loci reconciled in
# 32f. Only unambiguous coding assignments can contribute to this panel.
te[, include := chrom %in% autosomes & is.finite(log2FoldChange)]
workbook[, eligible := unambiguous & gene_type == "protein_coding"]
index <- match(workbook$name,development$gene_symbol)
workbook[, young_vs_adult := development$log2FoldChange[index]]
workbook[, wb := eligible & is.finite(adult_lfc)]
workbook[, p12 := eligible & is.finite(P13_lfc)]
workbook[, dev := eligible & is.finite(young_vs_adult) & is.finite(adult_mean)]
unmatched <- workbook[eligible == TRUE & is.na(index), .(name, Ensembl_ID,chrom,start,end)]
cat(nrow(unmatched),"eligible loci without a control age workbook row\n")
print(head(unmatched))
print(workbook[name == "Kirrel3", .(name, Ensembl_ID,chrom,start,end,unambiguous,wb,p12,dev)])

# The start is the first transcribed base. For a minus-strand locus use
# end minus one, distinct from the minus-strand ABC boundary in 32f.
te_rows <- te[include == TRUE, .(chrom,start,end,ensembl = gene_id_unversioned,
    effect = log2FoldChange, expression = baseMean, strand, name = gene_symbol)]
adult_rows <- workbook[wb == TRUE, .(chrom,start,end,ensembl = Ensembl_ID,
    effect = adult_lfc, expression = adult_mean,strand,name)]

# 34q1.2  Retain early RNA and normal developmental changes ---------------
# The early label covers P11–P12 RNA. The control workbook reports
# young over adult. Reverse it for the adult-over-young comparison.
# Its weight is still the adult workbook abundance, as in the source.
early_rows <- workbook[p12 == TRUE, .(chrom,start,end,ensembl = Ensembl_ID,
    effect = P13_lfc, expression = P13_mean,strand,name)]
age_rows <- workbook[dev == TRUE, .(chrom,start,end,ensembl = Ensembl_ID,
    effect = -young_vs_adult, expression = adult_mean,strand,name)]
populations <- list(te = te_rows, wb = adult_rows, p12 = early_rows, dev = age_rows)
for (panel in names(populations)) {
    x <- populations[[panel]]
    x[, tss := fifelse(strand == "+",as.integer(start),as.integer(end) - 1L)]
    if (anyDuplicated(x$ensembl)) {
        print(x[duplicated(ensembl)][1]); stop("Repeated gene in ",panel)
    }
    stopifnot(all(x$chrom %in% autosomes), all(is.finite(x$expression)), all(x$expression >= 0),
              all(x$strand %in% c("+","-")), all(x$start <= x$tss & x$tss < x$end))
    cat(panel,nrow(x),"genes\n")
}
flow <- data.table(panel = names(populations), candidates = c(nrow(te),rep(nrow(workbook),3L)),
                   included = vapply(populations,nrow,1L))
flow[, excluded := candidates - included]
candidates <- rbindlist(list(te = te[, .(name = gene_symbol, ensembl = gene_id_unversioned,
        chrom,start,end,strand,autosome = chrom %in% autosomes, effect = is.finite(log2FoldChange),te = include)],
    workbook = workbook[, .(name, ensembl = Ensembl_ID,chrom,start,end,strand,unambiguous,
        coding = gene_type == "protein_coding", age_row = !is.na(index),wb,p12,dev)]), idcol = "source",fill = TRUE)
fwrite(candidates,file.path(out,"rna_candidates.tsv.gz"),sep = "\t",na = "NA")
fwrite(flow,file.path(out,"rna_flow.tsv"),sep = "\t")
saveRDS(populations,file.path(out,"rna_populations.rds"))
cat("Saved candidate and eligible RNA loci in",out,"\n")
