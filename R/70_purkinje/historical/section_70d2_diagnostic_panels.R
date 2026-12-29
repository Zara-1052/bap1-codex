# 70_purkinje/historical/section_70d2_diagnostic_panels.R
# Which features of the older nine plots depend on the track threshold?
# Unit: a matched gene, or a quantile of a matched cohort's gene shares.
# Inputs: 70d binary64 comparison and 70f unfloored and common-strand estimates.
# Outputs: 70_purkinje/historical/panels/{original,unfloored,common}.{rds,pdf}
# Working directory: research/R
# Rscript 70_purkinje/historical/section_70d2_diagnostic_panels.R
# These are diagnostics for a withdrawn interpretation. Start with 70g.

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
root <- "70_purkinje"
out <- file.path(root,"historical/panels")
dir.create(out,showWarnings=FALSE)
original <- readRDS(file.path(root,"historical/binary64/estimates.rds"))
scenarios <- readRDS(file.path(root,"tables/share_comparisons.rds"))
cases <- list(original=original,unfloored=scenarios[["unfloored_all by_name"]],
              common=scenarios[["shared_strands same_interval"]])
panel_name <- c(original="Historical rule with a coverage cutoff",
    unfloored="Same tracks without the coverage cutoff",
    common="Shared adult strand positions and matching gene intervals")
genes_to_label <- c("Syt1","Zbtb20","Trpm3","Epha3","Mcu","Cntnap2","Lpp","Dlgap1","Arhgap26","Cdh8")
palette <- c("Bap1"="#A43135","Tet"="#237B58")
theme <- theme_minimal(base_size=10)+theme(panel.grid.minor=element_blank(),
     axis.title=element_text(colour="#16324B"),plot.title=element_text(face="bold",size=11),
     legend.position="bottom",legend.title=element_blank(),plot.margin=margin(8,10,7,9))
colours <- list(scale_fill_manual(values=palette),scale_colour_manual(values=palette))

# 1. The density panels share the same symbols. The absolute change
# and relative change use different denominators. Use all finite
# observations, including the point masses at zero and minus one.
long_shares <- function(d) {
  bind_rows(transmute(d,gene,chromatin_state,study="Bap1",control=ratio_ctrl_bap1,
               delta=delta_ratio_bap1,relative=relative_delta_bap1),
            transmute(d,gene,chromatin_state,study="Tet",control=ratio_wt_tet,
               delta=delta_ratio_tet,relative=relative_delta_tet))
}
example <- long_shares(original$genes)
print(example %>% group_by(study) %>% summarise(n=n(),across(c(control,delta,relative),median)))

# 2. Retain the original paired-Wilcoxon annotations, separate QQ
# pairs and the exact labels selected by combined absolute change.
# The old plot grouped gains with partial losses. The legend here
# gives the actual numerical rule instead.
panel_data <- function(case) {
  d <- case$genes
  fit <- case$fit
  long <- long_shares(d)
  medians <- long %>% group_by(study) %>% summarise(across(c(control,delta,relative),median))
  labels <- d %>% mutate(distance=abs(delta_ratio_bap1)+abs(delta_ratio_tet)) %>%
     arrange(desc(distance)) %>% slice_head(n=15) %>%
     bind_rows(filter(d,gene %in% genes_to_label)) %>% distinct(gene,.keep_all=TRUE)
  effects <- data.frame(measure=rep(c("Absolute Cliff delta","Decreases (%)","Absolute Cohen d",
                                     "Absolute median\nrelative change"),each=2),
        study=rep(c("Bap1","Tet"),4),value=abs(fit$summary[c("lab_cliff","tet_cliff",
         "lab_pct_down","tet_pct_down","lab_cohen","tet_cohen","lab_relative","tet_relative")]))
  categories <- data.frame(study=rep(c("Bap1","Tet"),each=3),
        label=c("Below -0.5","-0.5 to below -0.1","At least -0.1","Equal to -1","Near zero","Other"),
        n=unname(fit$counts),pct=100*unname(fit$counts)/nrow(d))
  categories$label <- factor(categories$label,levels=categories$label)
  categories <- categories %>% group_by(study) %>%
     mutate(x=match(study,c("Bap1","Tet")),center=100-cumsum(pct)+pct/2,
            label_x=if_else(pct<8,x+.39,as.numeric(x)),
            text=case_when(pct<=3~"",pct<8~sprintf("%.1f%% (n=%s)",pct,format(n,big.mark=",",trim=TRUE)),
                 TRUE~sprintf("%.1f%%\n(n=%s)",pct,format(n,big.mark=",",trim=TRUE)))) %>% ungroup()
  states <- fit$states %>% mutate(label=sprintf("n = %s   BH %s",format(n,big.mark=",",trim=TRUE),
                    ifelse(p_adj<.001,"< 0.001",sprintf("= %.3f",p_adj))))
  list(genes=d,long=long,medians=medians,summary=fit$summary,absolute=fit$absolute,relative=fit$relative,
       labels=labels,effects=effects,categories=categories,states=states,diagnostics=fit$diagnostics)
}

# 3. Display the density inputs beside the correlated order statistics.
# The through-origin slopes compare distributions without pairing genes.
density_panel <- function(z,field,title,label) {
  ggplot(z$long,aes(.data[[field]],colour=study,fill=study))+
    geom_density(alpha=.24,linewidth=.7)+
    geom_vline(data=z$medians,aes(xintercept=.data[[field]],colour=study),linetype=2,linewidth=.65)+
    labs(title=title,x=label,y="Density")+colours+theme
}
quantile_panel <- function(data,slope,title) {
  ggplot(data,aes(tet_q,bap1_q))+geom_point(alpha=.3,size=.75,colour="#34495A")+
    geom_abline(intercept=0,slope=1,linetype=2,colour="grey55")+
    geom_abline(intercept=0,slope=slope,linewidth=.75,colour=palette[1])+
    coord_equal()+theme+labs(title=title,subtitle=sprintf("Through-origin slope %.4f",slope),
           x="Tet change quantile",y="Bap1 change quantile")
}

# 4. Draw a separate three-page comparison for each input definition.
# The points retain the source controls for label selection. Fixed
# label-placement seeds affect only where the names are printed.
for (name in names(cases)) {
  z <- panel_data(cases[[name]])
  title <- panel_name[[name]]
  suffix <- sprintf("%s genes   /   Bap1 cerebellar pools and Tet Purkinje profiles",
                    format(nrow(z$genes),big.mark=","))
  a <- density_panel(z,"control","A   Control fractions","H / (M + H)")
  b <- density_panel(z,"delta","B   Change in fraction","Mutant minus control")
  c <- quantile_panel(z$absolute,z$summary["qq_slope"],"C   Change quantiles")
  d <- ggplot(z$effects,aes(study,value,fill=study))+geom_col(width=.64)+
    geom_text(aes(label=sprintf("%.2f",value)),size=3,vjust=-.3)+
    scale_y_continuous(expand=expansion(mult=c(0,.24)))+facet_wrap(~measure,scales="free_y",ncol=2)+
    scale_fill_manual(values=palette)+theme+labs(title="D   Distribution comparisons",x=NULL,y=NULL)+
    theme(legend.position="none")
  e <- ggplot(z$genes,aes(delta_ratio_bap1,delta_ratio_tet))+
    geom_hline(yintercept=0,linetype=2,colour="grey55")+geom_vline(xintercept=0,linetype=2,colour="grey55")+
    geom_point(colour="#2D4254",alpha=.08,size=.5)+
    geom_smooth(method="lm",formula=y~x,colour="#AA3131",fill="#AA3131",alpha=.15,linewidth=.8)+
    ggrepel::geom_label_repel(data=z$labels,aes(label=gene),size=2.45,seed=762,max.overlaps=Inf,
                         min.segment.length=0,segment.colour="grey55",segment.size=.25,label.size=.12,
                         label.padding=.12,box.padding=.28,force=6,max.time=6,max.iter=6500)+theme+
    labs(title="E   Same-symbol changes",subtitle=sprintf("Spearman rho = %.4f",z$summary["rho"]),
       x="Bap1 change in H share",y="Tet change in H share")
  f <- ggplot(z$long,aes(study,delta,fill=study))+
    geom_boxplot(alpha=.7,outlier.size=.25,outlier.alpha=.2)+geom_hline(yintercept=0,linetype=2,colour="grey55")+
    facet_wrap(~chromatin_state,ncol=2,scales="free_y",labeller=as_labeller(function(x) gsub("_"," ",x)))+
    geom_text(data=z$states,aes(x=1.5,y=Inf,label=label),inherit.aes=FALSE,size=2.45,vjust=1.2)+
    scale_fill_manual(values=palette)+theme+theme(legend.position="none")+
    labs(title="F   Change by chromatin label",subtitle="Paired Wilcoxon tests within label",x=NULL,y="Change in H share")
  g <- density_panel(z,"relative","G   Relative changes","Change divided by control share")
  h <- quantile_panel(z$relative,z$summary["relative_qq_slope"],"H   Relative change quantiles")
  i <- ggplot(z$categories,aes(x,pct,fill=label))+geom_col(width=.65,colour="white")+
    geom_text(aes(x=label_x,y=center,label=text,hjust=if_else(pct<8,0,.5)),size=2.9)+
    scale_x_continuous(breaks=1:2,labels=c("Bap1","Tet"),limits=c(.45,2.95),expand=c(0,0))+
    scale_fill_manual(values=c("#BB4646","#EF9F76","#FBDCCD","#56AA83","#A3D9B3","#D6EFCF"))+
    scale_y_continuous(breaks=seq(0,100,25),expand=expansion(add=c(3,3)))+theme+theme(legend.position="right")+
    labs(title="I   Numerical categories",x=NULL,y="Genes (%)")
  # Save evaluated lines as well as the untransformed plotting tables.
  z$curves <- list(control=ggplot_build(a)$data[[1]],delta=ggplot_build(b)$data[[1]],
                    relative=ggplot_build(g)$data[[1]],scatter=ggplot_build(e)$data[[4]],
                    boxplots=ggplot_build(f)$data[[1]])
  saveRDS(z,file.path(out,paste0(name,".rds")))
  caption <- "The numerical categories do not identify an enzymatic mechanism. H denotes 5hmCG, M denotes 5mCG."
  heading <- plot_annotation(title=title,subtitle=suffix,caption=caption,
     theme=theme(plot.title=element_text(size=16,face="bold",colour="#16324B"),
                 plot.margin=margin(12,14,10,14)))
  grDevices::cairo_pdf(file.path(out,paste0(name,".pdf")),width=12,height=8,onefile=TRUE)
  print(((a+b)/(c+d))+plot_layout(guides="collect")+heading)
  print((e+f)+plot_layout(widths=c(1.1,1))+heading)
  print((g+h)/i+plot_layout(heights=c(1,1))+heading)
  dev.off()
  cat(name,nrow(z$genes),"genes and",nrow(z$labels),"labels saved in",out,"\n")
}
