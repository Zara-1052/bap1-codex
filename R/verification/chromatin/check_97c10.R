source("verification/chromatin/discussion/check_display.R")

src <- "../investigations/rna/tables"
genes <- fresh("locus_rna")
arms <- genes[branch=="retained"]
for (model_id in unique(arms$model)) {
  x <- arms[model==model_id]
  y <- read_source(file.path(src,paste0(model_id,"_genes.tsv")))
  y <- y[gene_symbol=="Iqsec3" | (model_id=="salmon_adult_adjusted" & grepl("^Hox[a-d][0-9]+$",gene_symbol))]
  # Same tximport and DESeq2 output. Require exact agreement on the
  # published decimal values, including tiny adjusted probabilities.
  compare_tables(paste0("97c10_",model_id),x[,names(y),with=FALSE],y,"gene_id")
}
samples <- read_source(file.path(src,"public_rnaseq_biology.tsv"))
x <- fresh("rna_scope")
y <- samples[,.(n=.N),by=.(stage,age_days,condition)]
compare_tables("97c10_scope",x,y,c("stage","age_days","condition"))
hox <- fresh("hox_pairs")[version=="reported",.(pair,e_ctrl,e_mut,log2_share_ratio=log2_ratio)]
h <- read_source("../investigations/ub_composition/other_assays/results/hox_pair_effects.tsv")
compare_printed("97c10_hox",hox,h[assay=="H2AK119ub_adult_reference",names(hox),with=FALSE],"pair","%.5g")
ring <- fresh("ring_pairs")[version=="reported",!c("designated","version")]
original <- read_source("../reviews/opus_audit/code_delegates_2/verify/results/v6_ring1b_by_pair.tsv")
compare_printed("97c10_ring",ring,original,c("pair","date"),"%.4f")
a <- arms[stage=="p12"]
b <- arms[gene_symbol=="Iqsec3" & stage=="adult"]
other <- arms[gene_symbol!="Iqsec3"]
r <- fresh("ring_support")[version=="reported" & designated==TRUE]
stopifnot(all(other[in_model==TRUE,padj]>.9),r$pairs==r$positive_adjusted)
p <- "locus_rna.tsv"
notes <- "The early all-library import includes four P11 and six P12 animals."
cells <- list(
 claim("N372","early coefficient","+0.513",a$log2FoldChange,3,p,explanation=notes),
 claim("N372","early ratio","1.43×",a$fold,2,p,"fold"),
 claim("N372","early adjusted p","3.0 × 10⁻⁶",a$padj*1e6,1,p,"10^-6",target=3),
 claim("N373","adult coefficient","+1.303",b$log2FoldChange,3,p),
 claim("N373","adult ratio","2.47×",b$fold,2,p,"fold"),
 claim("N373","adult adjusted p","4.8 × 10⁻⁴⁶",b$padj*1e46,1,p,"10^-46",target=4.8),
 claim("N540","Hox H2AK119ub change","−0.63",fresh("hox_share")[version=="reported",per_pair],2,"hox_share.tsv"),
 claim("N540","Hox expressed","two",sum(other$in_model),-1,p,"genes",target=2),
 claim("N540","Hox symbols","39",nrow(other),-1,p,"genes"),
 claim("A27","dated RING1B contrasts","three",r$pairs,-1,"ring_support.tsv","pairs",
       "All designated adjusted estimates positive. Two of three raw estimates positive.",target=3))
save_checks("97c10",do.call(rbind,cells))

