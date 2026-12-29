# 65_methylation_panels/section_65p17b_scatter_statistics.R
# How were gene counts, quadrant labels and correlation tests constructed?
# Unit    One displayed change and its assigned gene's mean GST fold.
# Inputs  65p17 complete gene and dot tables.
# Outputs 65_methylation_panels/tables/ lab68.tsv, lab69.tsv, lab70.tsv,
#         scatter_geometry.tsv, interaction_fits.rds and paired_drops.tsv.
# From research/R run
# Rscript 65_methylation_panels/section_65p17b_scatter_statistics.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
master <- read_panel_file("scatter_genes.tsv.gz")
panels <- read_panel_file("scatter_dots.rds")
categories <- filter(read_panel_file("scatter_correlations.tsv"),universe=="all")$mark_category
clip <- .995
keep_label <- c("Syt1","Zbtb20","Trpm3","Epha3","Mcu","Cntnap2","Lpp","Dlgap1","Arhgap26","Cdh8")

# 1. Axis clipping is a display rule. Use all finite pairs in the
# correlation, then exclude exact zeros only for the quadrant counts.
describe_axes <- function(d,id,key) {
  x <- d$x
  y <- d$y
  h <- quantile(abs(x),clip,names=FALSE)
  v <- quantile(abs(y),clip,names=FALSE)
  q <- c(sum(x<0 & y>0),sum(x>0 & y>0),sum(x<0 & y<0),sum(x>0 & y<0))
  data.frame(panel=id,category=key,quadrant=c(2,1,3,4),n=q,n_nonzero=sum(q),n_dots=length(x),
        pct=100*q/sum(q),x_limit=h,y_limit=v,label_x=c(-1,1,-1,1)*h*.92,
        label_y=c(1,1,-1,-1)*v*.92,hjust=c(0,1,0,1),vjust=c(1,1,0,0))
}
nominal <- function(x,y) {
  test <- cor.test(x,y,method="spearman")
  c(rho=unname(test$estimate),p=test$p.value)
}
total <- separate <- selected <- geometry <- fits <- list()
for (j in seq_along(categories)) {
  label <- categories[j]
  rows <- master[master$mark_category==label,]
  p68 <- panels$total[panels$total$category==label,]
  p69 <- panels$marks[panels$marks$category==label,]
  p70 <- panels$selected[panels$selected$category==label,]
  ids <- paste0(68:70,letters[j])
  geometry[[ids[1]]] <- describe_axes(p68,ids[1],label)
  geometry[[ids[2]]] <- describe_axes(p69,ids[2],label)
  geometry[[ids[3]]] <- describe_axes(p70,ids[3],label)
  q <- geometry[[ids[1]]]
  t <- nominal(p68$x,p68$y)
  total[[j]] <- data.frame(panel=ids[1],mark_category=label,n_genes=sum(q$n),
      spearman_rho=t[1],spearman_p=t[2],n_Q1_hyper_mecp2up=q$n[2],n_Q2_hypo_mecp2up=q$n[1],
      n_Q3_hypo_mecp2down=q$n[3],n_Q4_hyper_mecp2down=q$n[4])

  # 2. Historical inferential tests only. The same gene contributes
  # two scores in the interaction fit. The Fisher transform used an
  # independent-samples standard error even though the two rhos share
  # both the genes and the response.
  p69$modality <- factor(p69$modality,levels=c("5mC","5hmC"))
  m <- nominal(rows$mc_diff,rows$mecp2_mean_fold)
  h <- nominal(rows$hmc_diff,rows$mecp2_mean_fold)
  model <- lm(y~x*modality,data=p69)
  interaction <- coef(summary(model))["x:modality5hmC",]
  fisher_z <- (atanh(m[1])-atanh(h[1]))/sqrt(2/(nrow(rows)-3))
  separate[[j]] <- data.frame(panel=ids[2],mark_category=label,n_genes=nrow(rows),
    spearman_rho_5mC=m[1],spearman_p_5mC=m[2],spearman_rho_5hmC=h[1],spearman_p_5hmC=h[2],
    interaction_estimate=interaction[1],interaction_p=interaction[4],interaction_significant=interaction[4]<alpha,
    fisher_z_rho_comparison=fisher_z,fisher_z_p=2*pnorm(-abs(fisher_z)))
  fits[[ids[2]]] <- list(coefficients=coef(model),design=model.matrix(model),residual=residuals(model),
      gene=p69$gene,labels=p69$gene %in% keep_label & p69$modality=="5mC")

  # 3. The selected correlation pools the two types of change. Count
  # a twice-plotted gene once in n_genes and twice in n_dots.
  s <- nominal(p70$x,p70$y)
  selected[[j]] <- data.frame(panel=ids[3],mark_category=label,n_genes=n_distinct(p70$gene),n_dots=nrow(p70),
     spearman_rho=s[1],spearman_p=s[2],n_both=sum(rows$mc_sig & rows$hmc_sig),
     n_mc_only=sum(rows$mc_sig & !rows$hmc_sig),n_hmc_only=sum(!rows$mc_sig & rows$hmc_sig),
     n_neither=sum(!rows$mc_sig & !rows$hmc_sig))
}
print(bind_rows(total))
print(bind_rows(separate))
print(bind_rows(selected))
write_precise(bind_rows(total),file.path(panel_dir,"lab68.tsv"))
write_precise(bind_rows(separate),file.path(panel_dir,"lab69.tsv"))
write_precise(bind_rows(selected),file.path(panel_dir,"lab70.tsv"))
write_precise(bind_rows(geometry),file.path(panel_dir,"scatter_geometry.tsv"))
saveRDS(fits,file.path(panel_dir,"interaction_fits.rds"))

# 4. As a sensitivity analysis retain both marks of each gene and
# remove one autosome at a time. This probes genomic stability of
# the difference in correlations, conditional on the pooled samples.
paired_estimate <- function(d) {
  a <- cor(d$mc_diff,d$mecp2_mean_fold,method="spearman")
  b <- cor(d$hmc_diff,d$mecp2_mean_fold,method="spearman")
  slopes <- coef(lm(mecp2_mean_fold~hmc_diff,data=d))[2]-coef(lm(mecp2_mean_fold~mc_diff,data=d))[2]
  data.frame(n=nrow(d),rho_mc=a,rho_hmc=b,difference=a-b,slope_h_minus_m=unname(slopes))
}
deletions <- bind_rows(lapply(categories,function(label) {
  d <- filter(master,mark_category==label,chr %in% mouse_autosomes)
  bind_rows(lapply(c("none",mouse_autosomes),function(chr) {
    data.frame(mark_category=label,omitted=chr,paired_estimate(d[d$chr!=chr,]))
  }))
}))
limits <- deletions %>% group_by(mark_category) %>%
   summarise(rho_gap=difference[omitted=="none"],lowest=min(difference),highest=max(difference),
             lowest_slope=min(slope_h_minus_m),highest_slope=max(slope_h_minus_m),.groups="drop")
print(limits)
write_precise(deletions,file.path(panel_dir,"paired_drops.tsv"))
cat("Saved 12 historical scatter panels and paired omission checks in",panel_dir,"\n")
