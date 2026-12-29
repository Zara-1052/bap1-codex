# 29_contacts/section_29z11_rna_assignments.R
# Does each workbook quantity follow its named transcript, either strand or the opposite strand?
# Unit    a workbook gene in one matched adult sample, and one gene-model result per RNA analysis
# Inputs  29z09 fragment counts, 10/11 model estimates, workbook counts and matched samples
# Outputs 29_contacts/tables/ zic_rna_other.tsv, zic_rna_wb.tsv, zic_strand_check.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z11_rna_assignments.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
chapter10 <- "10_rna/tables"
chapter11 <- "11_workbooks/tables"
targets <- c("Zic1","Zic4","Gm29478","Gm28703","Gm28652","Gm31409")
tables <- c("p12_early_modality_genes","adult_genes","p12_early_modality_recovered_joint_genotype_age_interaction",
            "adult_te_age_sex_adjusted_genes","salmon_p12_original_only_adjusted_genes",
            "salmon_p12_no_largest_adjusted_genes")
summary_fields <- c("gene_symbol","baseMean","log2FoldChange","lfcSE","pvalue","padj","ci95_low_log2","ci95_high_log2")
paths <- file.path(c(rep(chapter11,3),rep(chapter10,3)),paste0(tables,".tsv"))

# 29z11.1  Preserve missing and renamed records across six comparisons ----
# The recovered model tests an age-by-genotype interaction. The
# other five estimate mutant minus control within a single cohort.
records <- audit <- list()
for (i in seq_along(paths)) {
  result <- fread(paths[i],select=summary_fields,na.strings="NA")
  result[,original_symbol:=gene_symbol]
  result[gene_symbol=="RP24-90N20.1",gene_symbol:="Gm31409"]
  hits <- result[gene_symbol %in% targets]
  stopifnot(!anyDuplicated(hits$gene_symbol))
  aligned <- hits[match(targets,gene_symbol)]
  audit[[i]] <- data.table(source=tables[i],gene=targets,as_written=aligned$original_symbol,
                           matched=!is.na(aligned$gene_symbol),effect_available=!is.na(aligned$log2FoldChange))
  aligned[,gene_symbol:=targets]
  records[[i]] <- cbind(aligned[,..summary_fields],source=tables[i])
}
other <- rbindlist(records)
print(other[gene_symbol %in% c("Zic1","Zic4"),.(gene_symbol,source,log2FoldChange,padj)])
write_precise(other,file.path(out,"zic_rna_other.tsv"))
fwrite(rbindlist(audit),file.path(out,"zic_model_membership.tsv"),sep="\t",na="NA")

# 29z11.2  Connect the workbook columns to their public library names ----
# Chapter 11 identified reciprocal expression matches. Each workbook
# sample must map to exactly one public library before comparing counts.
inferred <- fread(file.path(chapter11,"adult_inferred_integer_counts.tsv"))
crosswalk <- fread(file.path(chapter11,"adult_workbook_te_library_matches.tsv"))
measurements <- fread(file.path(out,"zic_rna_counts.tsv"))
stopifnot(all(crosswalk$mutual_best),!anyDuplicated(crosswalk$public_name),
          !anyDuplicated(crosswalk$workbook_sample),!anyDuplicated(inferred$gene_symbol))
workbook <- as.matrix(inferred[,crosswalk$workbook_sample,with=FALSE])
gene_row <- match(measurements$gene,inferred$gene_symbol)
sample_column <- match(measurements$sample,crosswalk$public_name)
stopifnot(!anyNA(gene_row),!anyNA(sample_column))
measurements[,wb:=workbook[cbind(gene_row,sample_column)]]
measurements[,either:=body+opposite]
print(measurements[gene=="Gm28652",.(sample,wb,body,opposite,exon)])
fwrite(measurements,file.path(out,"zic_rna_wb.tsv"),sep="\t")

# 29z11.3  Test orientation separately from absolute count agreement ----
# A high correlation can coexist with a large systematic difference.
# Compare the same animals on all definitions. Constant read counts
# have no estimable correlation.
orientation <- c("body","opposite","either","exon")
study <- melt(measurements,id.vars=c("sample","gene","wb"),measure.vars=orientation,
              variable.name="strand",value.name="raw_count",variable.factor=FALSE)
agreement <- study[,.(n=.N,workbook=mean(wb),raw=mean(raw_count),
       pearson=if (uniqueN(raw_count)>1L) cor(raw_count,wb) else NA_real_,
       mae=mean(abs(raw_count-wb)),rmse=sqrt(mean((raw_count-wb)^2))),by=.(gene,strand)]
agreement <- agreement[order(gene,match(strand,orientation))]
print(agreement[gene %in% c("Zic1","Zic4","Gm28652")])
write_precise(agreement,file.path(out,"zic_strand_check.tsv"))
cat("Saved RNA estimates and strand agreement in",out,"\n")
