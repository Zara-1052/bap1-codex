# 67_snp_blocks/section_67j2_rna_enrichment.R
# Are genes inside the linked span unusually likely to change RNA?
# Unit    One tested adult vM10 gene or a mapped published P12 symbol.
# Inputs  67j intervals, 10d adjusted adult calls and 11a early-modality rows.
# Outputs 67_snp_blocks/tables/{rna_de_enrichment_in_interval,de_genes_in_interval_*,rna_de_recount}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67j2_rna_enrichment.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
reference <- Sys.getenv("SNP_RNA","10_rna/tables")
adult <- read.delim(file.path(reference,"salmon_adult_adjusted_genes.tsv"))
p12 <- read.delim("11_workbooks/tables/p12_early_modality_genes.tsv")
intervals <- read.delim(file.path(out,"genotype_associated_intervals.tsv"))
regions <- list(full=subset(intervals,group=="fwer05"),core=subset(intervals,group=="core_span"))
data.table::setDTthreads(1L)

# 1. The archived P12 merge kept the first adult locus for each
# symbol, using the full catalog before restricting to tested genes.
# Inspect absent and duplicated candidates separately.
index <- match(p12$gene_symbol,adult$gene_symbol)
duplicates <- duplicated(adult$gene_symbol) | duplicated(adult$gene_symbol,fromLast=TRUE)
ambiguous <- p12$gene_symbol %in% adult$gene_symbol[duplicates]
assignment <- data.frame(gene_symbol=p12$gene_symbol,proposed=adult$gene_id[index],
              in_workbook=p12$gencode_vM10_gene_id_from_symbol,unmatched=is.na(index),ambiguous)
print(with(assignment,table(unmatched,ambiguous)))
write_precise(assignment,file.path(out,"p12_assignments.tsv.gz"))
write_precise(adult[duplicates & adult$gene_symbol %in% p12$gene_symbol,
                    c("gene_symbol","gene_id","chrom","start","end")],file.path(out,"multiple_loci.tsv"))
p12[c("chrom","start","end")] <- adult[index,c("chrom","start","end")]
early <- p12[!is.na(index),]
analyzed <- subset(adult,in_model)
tested <- list(adult=analyzed[!is.na(analyzed$padj),],p12=early[!is.na(early$padj),])
cat("Adult",nrow(tested$adult),"and P12",nrow(tested$p12),"nonmissing adjusted tests\n")

# 2. Compare the fraction below BH 0.05 inside and outside the chosen
# region. The sample odds ratio and the conditional interval are distinct.
inside_region <- function(d,where,rule="midpoint") {
  mid <- (d$start+d$end)/2/1e6
  inside <- rep(FALSE,nrow(d))
  for (i in seq_len(nrow(where))) {
    lo <- where$start_mb[i]
    hi <- where$end_mb[i]
    included <- if (rule=="midpoint") mid>=lo & mid<hi else d$end>lo*1e6 & d$start<hi*1e6
    inside <- inside | (d$chrom==where$chrom[i] & included)
  }
  inside
}
enrichment <- function(d,inside,id,background=rep(TRUE,nrow(d))) {
  sig <- d$padj<.05
  outside <- !inside & background
  a <- sum(sig & inside)
  b <- sum(!sig & inside)
  c <- sum(sig & outside)
  e <- sum(!sig & outside)
  test <- fisher.test(matrix(c(a,b,c,e),nrow=2L,byrow=TRUE))
  data.frame(dataset=id,tested_inside=a+b,sig_inside=a,tested_outside=c+e,sig_outside=c,
    frac_sig_inside=a/max(a+b,1),frac_sig_outside=c/max(c+e,1),
    odds_ratio=a*e/(b*c),p_fisher=test$p.value,
    sig_inside_down=sum(sig & inside & d$log2FoldChange<0),
    sig_inside_up=sum(sig & inside & d$log2FoldChange>0),
    conditional_or=unname(test$estimate),lo=test$conf.int[1],hi=test$conf.int[2])
}
tests <- member <- list()
for (age in names(tested)) {
  data <- tested[[age]]
  for (group in names(regions)) {
    id <- paste(age,group,sep="_")
    inside <- inside_region(data,regions[[group]])
    tests[[id]] <- enrichment(data,inside,id)
    member[[id]] <- data.frame(dataset=id,gene_symbol=data$gene_symbol,chrom=data$chrom,
      start=data$start,end=data$end,inside,significant=data$padj<.05)
    significant <- data[inside & data$padj<.05,
                        c("gene_symbol","chrom","start","end","baseMean","log2FoldChange","padj")]
    significant <- significant[order(significant$padj),]
    print(head(significant))
    write_precise(significant,file.path(out,paste0("de_genes_in_interval_",id,".tsv")))
  }
}
results <- do.call(rbind,tests)
print(results)
write_precise(results,file.path(out,"rna_de_enrichment_in_interval.tsv"))
write_precise(do.call(rbind,member),file.path(out,"rna_membership.tsv.gz"))

# 3. Hold the review's fixed spans independent of the support branch.
# Vary both the overlap rule and the exclusion of chrX/Y/M from the
# background. This tests all adult genes with an adjusted P value.
data <- tested$adult
autosome <- !data$chrom %in% c("chrX","chrY","chrM")
variants <- list()
for (rule in c("midpoint","overlap")) {
  for (lo in c(49,44)) {
    hi <- if (lo==49) 69 else 72
    region <- data.frame(chrom="chr8",start_mb=lo,end_mb=hi)
    label <- paste0("chr8:",lo,"-",hi)
    inside <- inside_region(data,region,rule)
    all <- enrichment(data,inside,label)
    auto <- enrichment(data,inside,label,autosome)
    variants[[paste(rule,lo)]] <- data.frame(rule,interval=label,sig_in=all$sig_inside,
      tested_in=all$tested_inside,sig_out=all$sig_outside,tested_out=all$tested_outside,
      OR=all$odds_ratio,p=all$p_fisher,OR_autosomal_bg=auto$odds_ratio,p_autosomal_bg=auto$p_fisher)
  }
}
write_precise(do.call(rbind,variants),file.path(out,"rna_de_recount.tsv"))
cat("Saved the historical and independent interval comparisons in",out,"\n")
