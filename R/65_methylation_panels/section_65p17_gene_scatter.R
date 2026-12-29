# 65_methylation_panels/section_65p17_gene_scatter.R
# Does the mean assigned GST fold track the two DNA changes in the same way?
# Unit    One eligible gene symbol, with one dot per plotted measurement.
# Inputs  66t3 gene measurements, 65p02 GST means and 65p04 reference overlaps.
# Outputs 65_methylation_panels/tables/ scatter_genes.tsv.gz, scatter_excluded.tsv.gz,
#         scatter_dots.rds, scatter_correlations.tsv and initial_boolean_read.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p17_gene_scatter.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
db <- as.data.frame(readRDS(file.path(assay_tables,"legacy86/gene_marks.rds"))$genes)
gst <- read_panel_file("mecp2_gene_level_all_assigned.tsv.gz")
mc <- read_panel_file("dmr_states.rds")$gene_mc
unique_gene <- read_panel_file("cg_coordination_unique_symbols.tsv.gz")$gene
categories <- c("K27ac only (Active)","K27me3 + K27ac (Bivalent)","K27me3 only (Fac. Het)","Neither")
short <- c("Active","Bivalent","FacHet","Neither")

# 1. The laboratory combined the mean of all assigned GST peak folds
# with the 66t3 share-eligible release. Recover its 15-digit handoff
# before differencing the two group totals. The historical "modC" here
# is 5mC + 5hmC and omits untyped modified calls.
to_lab <- function(x) as.numeric(sprintf("%.15g",x))
input <- db %>% select(gene,chr,start,end,mc_diff,hmc_diff,mc_sig,hmc_sig,total_ctrl,total_mut) %>%
   mutate(across(c(mc_diff,hmc_diff,total_ctrl,total_mut),to_lab))
joined <- left_join(input,select(gst,gene,mecp2_mean_fold),by="gene",relationship="one-to-one")
excluded <- filter(joined,!is.finite(mecp2_mean_fold) | !is.finite(mc_diff) | !is.finite(hmc_diff))
measurements <- filter(joined,is.finite(mecp2_mean_fold),is.finite(mc_diff),is.finite(hmc_diff))
write_precise(excluded,file.path(panel_dir,"scatter_excluded.tsv.gz"))
cat(nrow(measurements),"joint measurements and",nrow(excluded),"excluded genes\n")

# 2. These four categories use any overlap with the two reference
# histone marks. "Bivalent" here means both anywhere in the gene.
# The separate bivalent peak file in the seven-state rule is unused.
flags <- mc %>% select(gene,chr,start,end,k27me3_overlap=H3K27me3,k27ac_overlap=H3K27ac)
master <- measurements %>%
  left_join(flags,by=c("gene","chr","start","end"),relationship="one-to-one") %>%
  mutate(mark_category=case_when(k27me3_overlap & k27ac_overlap ~ categories[2],
           k27me3_overlap ~ categories[3],k27ac_overlap ~ categories[1],TRUE ~ categories[4]),
     modc_diff=total_mut-total_ctrl,
     modc_direction=if_else(modc_diff>0,"Hypermethylated","Hypomethylated"),
     sig_category=case_when(mc_sig & hmc_sig ~ "Both 5mC + 5hmC",mc_sig ~ "5mC only",
                 hmc_sig ~ "5hmC only",TRUE ~ "Neither"),
     unique_symbol=gene %in% unique_gene)
stopifnot(!anyNA(master),!anyDuplicated(master$gene))
print(with(master,table(mark_category,sig_category)))
write_precise(master,file.path(panel_dir,"scatter_genes.tsv.gz"))

# 3. Section 68 used one combined difference. Section 69 placed each
# gene twice, with a separate coefficient for each modification.
# Section 70 retained the significant dots and reported one pooled rho.
# A gene with two significant marks therefore has twice the weight.
dots <- function(d,field,modality,group) {
  data.frame(gene=d$gene,category=d$mark_category,modality,x=d[[field]],y=d$mecp2_mean_fold,color=group)
}
combined <- dots(master,"modc_diff","5mC + 5hmC",master$modc_direction) %>%
  arrange(desc(color=="Hypermethylated"))
m <- dots(master,"mc_diff","5mC","5mC")
h <- dots(master,"hmc_diff","5hmC","5hmC")
both <- master$mc_sig & master$hmc_sig
m_only <- master$mc_sig & !master$hmc_sig
h_only <- master$hmc_sig & !master$mc_sig
selected <- bind_rows(m[m_only,],h[h_only,],m[both,],h[both,])
selected$color <- master$sig_category[match(selected$gene,master$gene)]
panels <- list(total=combined,marks=bind_rows(h,m),selected=selected)
saveRDS(panels,file.path(panel_dir,"scatter_dots.rds"))
print(head(selected))

# 4. Compare the historical pooled number with each mark in the
# selected genes, each mark among its own calls, and all eligible genes.
# Also show the single-locus subset. All correlations are descriptive.
rho <- function(a,b) cor(a,b,method="spearman")
by_category <- function(d,category) {
  t <- d[d$mark_category==category,]
  chosen <- t$mc_sig | t$hmc_sig
  x <- c(t$mc_diff[t$mc_sig],t$hmc_diff[t$hmc_sig])
  y <- c(t$mecp2_mean_fold[t$mc_sig],t$mecp2_mean_fold[t$hmc_sig])
  data.frame(mark_category=category,mark=short[match(category,categories)],
    n_genes_all=nrow(t),n_genes_sec70=sum(chosen),n_dots=length(x),rho_pooled=rho(x,y),
    rho_mc_in_selection=rho(t$mc_diff[chosen],t$mecp2_mean_fold[chosen]),
    rho_hmc_in_selection=rho(t$hmc_diff[chosen],t$mecp2_mean_fold[chosen]),
    rho_mc_dots_only=rho(t$mc_diff[t$mc_sig],t$mecp2_mean_fold[t$mc_sig]),
    rho_hmc_dots_only=rho(t$hmc_diff[t$hmc_sig],t$mecp2_mean_fold[t$hmc_sig]),
    rho_mc_all=rho(t$mc_diff,t$mecp2_mean_fold),rho_hmc_all=rho(t$hmc_diff,t$mecp2_mean_fold))
}
active <- by_category(master,categories[1])
print(active)
for_populations <- function(d) bind_rows(lapply(categories,function(k) by_category(d,k)))
result <- bind_rows(all=for_populations(master),unique=for_populations(filter(master,unique_symbol)),.id="universe")
print(result)
write_precise(result,file.path(panel_dir,"scatter_correlations.tsv"))

# 5. Historical failed read only. An exact comparison of a Python
# boolean converted to text ("True") with uppercase "TRUE" dropped
# every significant observation. Preserve its consequence explicitly.
python_boolean <- function(flag) ifelse(flag,"True","False")
first <- master %>% mutate(mc_sig=python_boolean(mc_sig)=="TRUE",hmc_sig=python_boolean(hmc_sig)=="TRUE") %>%
  group_by(mark_category) %>% summarise(n_genes_all=n(),n_genes_sec70=sum(mc_sig | hmc_sig),
     n_dots=sum(mc_sig)+sum(hmc_sig),.groups="drop")
print(first)
write_precise(first,file.path(panel_dir,"initial_boolean_read.tsv"))
cat("Saved pooled and separate gene correlations in",panel_dir,"\n")
