# 65_gst_exposure/section_65ge02_selected_master.R
# Why did the selected gene lists give an apparent fivefold enrichment?
# Unit    One section 59 gene, including genes missing from the GST export.
# Inputs  65gg04–06 membership, 66t2 selected GST rows and 70h neuronal mappings.
# Outputs 65_gst_exposure/tables/{gst_backgrounds.tsv,old_joint_counts.tsv,
#         old_fisher.tsv,old_genes.tsv.gz}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge02_selected_master.R

source("65_gst_exposure/local_inputs.R")
master <- query_genes("GST_gene_classes.tsv.gz")
dna <- query_genes("coord_definition_membership.tsv.gz")
cache <- read_gst("selected_gene_matrix.tsv.gz",file.path(assay_tables,"legacy86"))
neuronal <- unique(read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")$symbol)

# 1. Which of the genes with a call in both modifications were
# exported? Recover the intended sign from the two continuous changes.
called <- subset(dna,dmr_qvalue_mc<threshold & dmr_qvalue_hmc<threshold)
coordinated <- subset(called,mod_difference_mc>0 & mod_difference_hmc<0)
export <- subset(coordinated,adult_assigned_GST)
stopifnot(all(cache$dmr_qvalue<threshold),!anyDuplicated(cache$gene),
          setequal(export$gene,dna$gene[dna$recorded]))
m <- data.frame(gene=master$gene,selected=master$gene %in% cache$gene,
     available=is.finite(master$mecp2_nearest_fdr),up=master$legacy_classes=="up_only",
     neuronal=master$gene %in% neuronal,coordinated=master$gene %in% export$gene)
print(with(m,table(selected,available)))
print(with(m,table(up,coordinated)))
stopifnot(all(m$selected==m$available))
write_precise(m,file.path(local_tables,"old_genes.tsv.gz"))

# 2. Count all rows of the earlier universe. Its missing labels were
# treated as negative. Keep the historical table separate from the
# mutually measured loci in the next section.
counts <- data.frame(test=c("Section 59 master","GST table selected for 5mCG",
  "Called both","Coordinated","Exported coordinated","Up label","Coordinated among up",
  "Coordinated among remainder"),
  n=c(nrow(m),nrow(cache),nrow(called),nrow(coordinated),sum(m$coordinated),sum(m$up),
      sum(m$up & m$coordinated),sum(!m$up & m$coordinated)))
print(counts)
write_precise(counts,file.path(local_tables,"gst_backgrounds.tsv"))
joint <- as.data.frame(with(m,table(neuronal,coordinated,up)))
write_precise(joint,file.path(local_tables,"old_joint_counts.tsv"))

# 3. Base R's default conditional interval is the one used to check
# the original figure. The three p values share a BH family here.
fisher <- function(first,second,label) {
  test <- fisher.test(table(first,second))
  data.frame(comparison=label,overlap=sum(first & second),set_a_size=sum(first),set_b_size=sum(second),
    odds_ratio=unname(test$estimate),ci_lo=test$conf.int[1],ci_hi=test$conf.int[2],p_value=test$p.value)
}
results <- with(m,rbind(
  fisher(neuronal,coordinated,"Neuronal × Coordinated"),
  fisher(neuronal,up,"Neuronal × MeCP2-Up"),
  fisher(coordinated,up,"Coordinated × MeCP2-Up")))
results$p_adj <- p.adjust(results$p_value,"BH")
print(results)
write_precise(results,file.path(local_tables,"old_fisher.tsv"))
cat("Saved the selection cascade and historical tests in",local_tables,"\n")
