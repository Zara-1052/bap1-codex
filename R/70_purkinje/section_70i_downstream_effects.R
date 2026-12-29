# 70_purkinje/section_70i_downstream_effects.R
# Does the earlier neuronal correlation survive a change of coverage rule?
# Unit: one shared symbol, stratified by the sets used in lab panels 61f and 78d.
# Inputs: 70f alternative controls and 70h locked gene populations.
# Outputs: 70_purkinje/tables/{downstream_correlations,median_bars}.tsv,
# downstream_points.tsv.gz and figures/neuronal_comparison.pdf
# Working directory: research/R
# Rscript 70_purkinje/section_70i_downstream_effects.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
source("70_purkinje/share_comparison.R")
root <- "70_purkinje"
tables <- file.path(root,"tables")
figures <- file.path(root,"figures")
dir.create(figures,showWarnings=FALSE)
labels <- read.delim(file.path(tables,"neuronal_labels.tsv"))
specs <- readRDS(file.path(tables,"share_comparisons.rds"))
panels <- c("floor_all by_name","unfloored_all by_name","shared_strands same_interval")
titles <- c("Historical cutoff","Cutoff removed","Shared strands and intervals")

# 1. In the two earlier scatters, filter on a finite pair after
# joining the lab changes and the external gene table by name.
# Add measurements from each alternative before selecting a subgroup.
populations <- function(d) {
  x <- inner_join(d,select(labels,gene,narrow,broad,synapse,coordinated),
                  by="gene",relationship="one-to-one") %>% arrange(gene)
  stopifnot(nrow(x)==nrow(d))
  x %>% mutate(group61=if_else(narrow,"Neuronal","Other"),
               group78=case_when(synapse~"Synapse/axon",broad~"Broader neuronal",TRUE~"Non-neuronal"))
}
example <- populations(specs[[panels[1]]]$genes)
print(table(example$group61,example$group78))

# 2. The data-dependent GO list in 61 and the broad list in 78
# have different denominators. Retain the two all-gene calculations
# and each coordinated subset as an internal check.
by_group <- function(x) {
  all <- rep(TRUE,nrow(x))
  narrow <- list("All genes"=all,Neuronal=x$narrow,Coordinated=x$coordinated)
  wide <- list("All genes"=all,"Non-neuronal"=!x$broad,"Neuronal (broad)"=x$broad,
          "Synapse/axon"=x$synapse,Coordinated=x$coordinated)
  estimate <- function(mask,group) {
    n <- sum(mask)
    if (n<5L) return(NULL)
    fit <- rank_test(x$delta_ratio_bap1[mask],x$delta_ratio_tet[mask])
    data.frame(group,n,rho=fit[[1]],p_value=fit[[2]])
  }
  lists <- list("61f"=narrow,"78d"=wide)
  bind_rows(lapply(names(lists),function(v) {
    groups <- lists[[v]]
    data.frame(source=v,bind_rows(Map(estimate,groups,names(groups))))
  }))
}
points <- summaries <- bars <- list()
for (name in names(specs)) {
  z <- specs[[name]]
  x <- populations(z$genes)
  summaries[[name]] <- data.frame(spec=name,by_group(x))
  if (name %in% panels) points[[name]] <- data.frame(spec=name,x)
  # 3. Panel 81e re-read six-place medians and a four-place quotient.
  # Preserve those displayed values separately. Dividing two small or
  # differently signed medians has no mechanistic interpretation.
  m <- z$fit$summary
  bars[[name]] <- data.frame(spec=name,study=c("Bap1","Tet"),
     median_delta=unname(m[c("lab_median","tet_median")]),
     plot_value=as.numeric(sprintf("%.6f",m[c("lab_median","tet_median")])),
     displayed_ratio=as.numeric(sprintf("%.4f",m["ratio_of_medians"])),row.names=NULL)
}
results <- bind_rows(summaries)
points <- bind_rows(points)
bars <- bind_rows(bars)
print(results %>% filter(spec %in% panels,source=="78d") %>% select(spec,group,n,rho))
print(bars %>% filter(spec %in% panels))
write_precise(results,file.path(tables,"downstream_correlations.tsv"))
write_precise(points,file.path(tables,"downstream_points.tsv.gz"))
write_precise(bars,file.path(tables,"median_bars.tsv"))

# 4. Hold the axes constant across the three comparisons. The two
# colors in the earlier narrow analysis and three later labels are
# distinct classifications of the same plotted points.
points$spec <- factor(points$spec,panels,titles)
style <- theme_minimal(base_size=10.5)+theme(legend.position="bottom",legend.title=element_blank(),
   panel.grid.minor=element_blank(),strip.text=element_text(face="bold"),
   plot.title=element_text(face="bold",size=12),plot.margin=margin(9,12,8,10))
scatters <- function(group,colours,title) {
  ggplot(points,aes(delta_ratio_tet,delta_ratio_bap1))+
    geom_point(aes(colour=.data[[group]]),size=.54,alpha=.3)+
    geom_smooth(method="lm",formula=y~x,colour="black",linewidth=.7,se=TRUE)+
    geom_hline(yintercept=0,colour="grey50",linetype=2,linewidth=.3)+
    geom_vline(xintercept=0,colour="grey50",linetype=2,linewidth=.3)+
    scale_colour_manual(values=colours)+facet_wrap(~spec,nrow=1)+style+
    labs(title=title,x="Tet change in H share",y="Bap1 change in H share")+
    guides(colour=guide_legend(override.aes=list(alpha=1,size=2.2)))
}
a <- scatters("group61",c(Neuronal="#D73027",Other="grey70"),"A   Original GO enrichment set")
b <- scatters("group78",c("Synapse/axon"="#D95F02","Broader neuronal"="#756BB1","Non-neuronal"="grey70"),
              "B   Broader neuronal set")
display <- bars %>% filter(spec %in% panels) %>% mutate(spec=factor(spec,panels,titles))
c <- ggplot(display,aes(study,plot_value,fill=study))+
    geom_col(width=.64)+geom_hline(yintercept=0,linewidth=.4)+
    geom_text(aes(label=sprintf("%+.3f",plot_value)),vjust=1.25,size=3.1)+
    facet_wrap(~spec,nrow=1)+scale_fill_manual(values=c(Bap1="#A43135",Tet="#697A88"))+
    scale_y_continuous(expand=expansion(add=c(.050,.025)))+style+theme(legend.position="none")+
    labs(title="C   Median changes from the three definitions",x=NULL,y="Median change")
plot <- (a/b/c)+plot_layout(heights=c(1,1,.62))+
   plot_annotation(title="The large median shift depends on the coverage rule",
        subtitle="Adult Bap1 cerebellar profiles and Purkinje Tet deletion   /   H share is 5hmCG divided by 5mCG + 5hmCG",
        caption="The historical comparison includes chrX. The last column uses common strands on autosomes and requires matching intervals.",
        theme=theme(plot.title=element_text(face="bold",size=16,colour="#1A3344"),
                    plot.caption=element_text(hjust=0),plot.margin=margin(12,16,12,16)))
ggsave(file.path(figures,"neuronal_comparison.pdf"),plot,width=12.3,height=11,device=cairo_pdf)
cat("Saved downstream diagnostics in",tables,"and",figures,"\n")
