# 65_gst_genes/section_65gg13_paired_totals.R
# Which pools contributed to the four whole-autosome differences, and what is unclassified?
# Unit    A DUET summary for one sex, batch and genotype, then a matched pair.
# Inputs  Adult run summary, 01a sample identities and 01c direct autosomal measurements.
# Outputs 65_gst_genes/tables/{global_pool_totals,global_pair_label_correction,
#         global_statistics,global_means}.tsv and figures/paired_totals.pdf.
# From research/R in cleave run
# Rscript 65_gst_genes/section_65gg13_paired_totals.R

suppressPackageStartupMessages(library(ggplot2))
source("65_gst_genes/gene_inputs.R")
report <- file.path(assay_root,"biomodal/upstream/duet-1.5.0_evoC_Bap1_run_6bp/reports",
                    "evoC_Bap1_run_duet-evoC_Summary.csv")
vendor <- read.csv(report)
metadata <- read.delim("01_measurements/tables/adult_evoC.tsv")
direct <- read.delim("01_measurements/tables/summaries.tsv")
figure <- "65_gst_genes/figures"
dir.create(figure,recursive=TRUE,showWarnings=FALSE)

# 1. Follow a library back to its measured totals. The vendor rounds
# total modification separately. Use the residual as the estimate of
# untyped modification in this release. Keep the 01c recount alongside.
i <- match(vendor$sample_id,metadata$sample)
j <- match(vendor$sample_id,direct$sample_id)
stopifnot(!anyNA(i),!anyNA(j),!anyDuplicated(i),!anyDuplicated(j))
totals <- data.frame(sample_id=vendor$sample_id,
    condition=ifelse(metadata$condition[i]=="ctrl","Control","Mutant"),
    sex=ifelse(metadata$sex[i]=="F","Female","Male"),batch=metadata$batch[i],
    "5mC_pct"=vendor$modality_summary_cg_autosomes_mc,
    "5hmC_pct"=vendor$modality_summary_cg_autosomes_hmc,
    modC_pct=vendor$modality_summary_cg_autosomes_modc,
    unmethylated_pct=vendor$modality_summary_cg_autosomes_c,check.names=FALSE)
totals$untyped_pct <- totals$modC_pct-totals[["5mC_pct"]]-totals[["5hmC_pct"]]
totals$recount_untyped_pct <- direct$unknown_pct[j]
totals$old_bar_sum <- totals[["5mC_pct"]]+totals[["5hmC_pct"]]+totals$unmethylated_pct
totals$restored_sum <- totals$old_bar_sum+totals$untyped_pct
stopifnot(all(abs(totals$restored_sum-100)<1e-5))
print(totals)
write_precise(totals,file.path(gene_out,"global_pool_totals.tsv"))

# 2. Match by both fields. Original display labels alternated sex
# while the measurements were sorted first by sex and then by batch.
ordered <- totals[order(totals$sex,totals$batch),]
ctrl <- subset(ordered,condition=="Control")
mut <- subset(ordered,condition=="Mutant")
stopifnot(nrow(ctrl)==4L,all(ctrl$sex==mut$sex),all(ctrl$batch==mut$batch))
fields <- c("5mC_pct","5hmC_pct","modC_pct","untyped_pct","unmethylated_pct")
pairs <- data.frame(ctrl[c("sex","batch")],mut[fields]-ctrl[fields],check.names=FALSE)
pairs$legacy_plot_label <- c("F-B1","M-B1","F-B2","M-B2")
pairs$correct_label <- paste0(substr(pairs$sex,1,1),"-B",pairs$batch)
print(pairs)
write_precise(pairs,file.path(gene_out,"global_pair_label_correction.tsv"))

# 3. Moving a display label leaves the three original paired tests
# unchanged. The historical paired test is control first. The displayed
# difference and standardized effect are mutant minus control.
test <- function(field) {
  x <- ctrl[[field]]
  y <- mut[[field]]
  paired <- wilcox.test(x,y,paired=TRUE)
  data.frame(modality=sub("_pct$","",field),
     ctrl_mean=mean(x),ctrl_sd=sd(x),mut_mean=mean(y),mut_sd=sd(y),
     delta_mean=mean(y)-mean(x),wilcox_p=paired$p.value,wilcox_V=unname(paired$statistic),
     ttest_p=t.test(x,y,paired=TRUE)$p.value,
     cohens_d=(mean(y)-mean(x))/sqrt((var(y)+var(x))/2))
}
tests <- do.call(rbind,lapply(fields[1:3],test))
means <- aggregate(totals[fields],totals["condition"],mean)
print(tests)
print(means)
write_precise(tests,file.path(gene_out,"global_statistics.tsv"))
write_precise(means,file.path(gene_out,"global_means.tsv"))

# 4. Show every pair and the small unclassified component. The rows
# retain the order of the measured libraries. The dot scale is common.
field_labels <- c("5mCG","5hmCG","Total modified C","Untyped","Unmodified")
values <- do.call(rbind,lapply(seq_along(fields),function(k)
   data.frame(pair=pairs$correct_label,quantity=field_labels[k],delta_pp=pairs[[fields[k]]])))
values$pair <- factor(values$pair,rev(pairs$correct_label))
values$quantity <- factor(values$quantity,field_labels)
write_precise(values,file.path(gene_out,"global_figure.tsv"))
plot <- ggplot(values,aes(delta_pp,pair))+
    geom_vline(xintercept=0,colour="#99B0BA")+
    geom_segment(aes(x=0,xend=delta_pp,yend=pair),colour="#B2C1C9",linewidth=.8)+
    geom_point(aes(colour=delta_pp>0),size=3)+facet_wrap(~quantity,nrow=1)+
    scale_colour_manual(values=c("FALSE"="#43749A","TRUE"="#BA623C"),guide="none")+
    scale_x_continuous(limits=c(-.65,.65),breaks=c(-.5,0,.5))+
    labs(x="Mutant minus control (percentage points)",y=NULL,
         title="Paired changes in adult autosomal CG modification",
         subtitle="Each row matches the same sex and batch across genotypes.",
         caption="Untyped is measured total modification minus classified 5mCG and 5hmCG.")+
    theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
       plot.title=element_text(face="bold"),plot.caption=element_text(hjust=0))
ggsave(file.path(figure,"paired_totals.pdf"),plot,width=10.5,height=4.1,device=cairo_pdf)
cat("Saved the eight measurements and corrected paired figure in",gene_out,"and",figure,"\n")
