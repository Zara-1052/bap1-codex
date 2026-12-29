# 70_purkinje/section_70g_coverage_figure.R
# How much of the historical median change can the assay cutoff produce?
# Unit: a matched autosomal gene. Ratios and effects are shown in points.
# Inputs: 70e density alternatives and unrounded WT and TKO gene signals.
# Outputs: 70_purkinje/tables/coverage_plot_{curves,cutoffs,bars}.tsv and
# figures/coverage.pdf and coverage.png
# Working directory: research/R
# Rscript 70_purkinje/section_70g_coverage_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
root <- "70_purkinje"
tables <- file.path(root,"tables")
figures <- file.path(root,"figures")
dir.create(figures,showWarnings=FALSE)
samples <- read.delim(file.path(tables,"body_signals.tsv.gz"))
matched <- readRDS(file.path(tables,"floor_by_gene.rds"))[["autosomes_exact ratio_columns"]]
summaries <- read.delim(file.path(tables,"floor.tsv"))
colours <- c(Control="#21668C","Tet triple KO"="#BA4932")
ink <- "#162D41"

# 1. Rank all per-gene amounts, preserving every tied observation.
# A score below one summed unit per 100 gene bases triggered a zero.
genes <- semi_join(samples,matched,by="gene")
stopifnot(nrow(genes)==nrow(matched))
curves <- bind_rows(data.frame(gene=genes$gene,group="Control",amount=100*(genes$re_mc_wt+genes$re_hmc_wt)),
                    data.frame(gene=genes$gene,group="Tet triple KO",amount=100*(genes$re_mc_ko+genes$re_hmc_ko))) %>%
   arrange(group,amount) %>% group_by(group) %>% mutate(cumulative=100*row_number()/n()) %>% ungroup()
cutoffs <- curves %>% group_by(group) %>% summarise(genes=n(),below=sum(amount<1),percent=100*mean(amount<1),.groups="drop")
print(cutoffs)

# 2. The counterfactual is a calculation using only WT composition.
# It changes the amount according to each gene's TKO record density.
specifications <- c("ratio_columns","WT_scaled_to_TKO_density","without_floor")
bars <- summaries %>% filter(scope=="autosomes_exact",spec %in% specifications) %>%
    mutate(y=3-match(spec,specifications),change=100*med_diff) %>% arrange(desc(y))
bars$label <- c("Historical cutoff","Control only at KO density","Same tracks without cutoff")
print(bars[c("label","measured","change")])
write_precise(curves,file.path(tables,"coverage_plot_curves.tsv"))
write_precise(cutoffs,file.path(tables,"coverage_plot_cutoffs.tsv"))
write_precise(bars,file.path(tables,"coverage_plot_bars.tsv"))

# 3. Keep the original y locations of all observations even when
# the displayed coverage range is restricted to the cutoff neighborhood.
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
             plot.title=element_text(face="bold",size=12,colour=ink),
             axis.title=element_text(colour=ink),plot.margin=margin(8,11,10,11),
             legend.title=element_blank(),legend.position="bottom")
a <- ggplot(curves,aes(amount,cumulative,colour=group))+
   geom_vline(xintercept=1,linetype="dashed",colour="grey50")+
   geom_step(direction="vh",linewidth=.9)+geom_point(data=cutoffs,aes(x=1,y=percent),size=2.5)+
   geom_text(data=cutoffs,aes(x=1.10,y=percent-4,label=sprintf("%.1f%%",percent)),hjust=0,
        fontface="bold",size=3.4,show.legend=FALSE)+
   scale_colour_manual(values=colours)+coord_cartesian(xlim=c(0,3.2),ylim=c(-1,104),expand=FALSE)+
   labs(title="A   Genes below the cutoff",x="Summed modification per 100 gene bases",
        y="Cumulative fraction of genes (%)")+style
b <- ggplot(bars,aes(change,y,fill=spec))+
   geom_vline(xintercept=0,colour="grey55")+
   geom_col(width=.52,orientation="y")+
   geom_text(aes(x=-.85,label=sprintf("%+.2f",change),colour=spec),hjust=1,size=3.5,fontface="bold")+
   scale_fill_manual(values=c(ratio_columns="#BA4932",WT_scaled_to_TKO_density="#67798A",without_floor="#21668C"))+
   scale_colour_manual(values=c(ratio_columns="white",WT_scaled_to_TKO_density="white",without_floor="#21668C"))+
   scale_y_continuous(breaks=2:0,labels=c("Historical\ncutoff","Control only\nat KO density","Same tracks\nwithout cutoff"))+
   coord_cartesian(xlim=c(-28,1),ylim=c(-.55,2.55),expand=FALSE)+style+
   labs(title="B   Effect on 5hmCG share",x="Median KO minus WT (points)",y=NULL)+
   theme(legend.position="none",panel.grid.major.y=element_blank())
fig <- a+b+plot_layout(widths=c(1,1.08))+
   plot_annotation(title="Sparse coverage creates apparent loss under the historical cutoff",
      subtitle=sprintf("Adult Purkinje cells  /  GSE166423  /  %s matched autosomal genes",
                       format(nrow(genes),big.mark=",")),
      caption=paste("The middle row holds the control share fixed and changes only the record density.",
         sprintf("The last row uses %s genes with positive sums in both groups. Read-depth bias can remain.",
              format(bars$measured[3],big.mark=",")),sep="\n"),
      theme=theme(plot.title=element_text(face="bold",size=15,colour=ink),
                  plot.subtitle=element_text(colour="#536674",size=11),
                  plot.caption=element_text(hjust=0,size=10,lineheight=1.2),
                  plot.margin=margin(12,14,10,14)))
ggsave(file.path(figures,"coverage.pdf"),fig,width=10.8,height=5.3,device=cairo_pdf)
ggsave(file.path(figures,"coverage.png"),fig,width=10.8,height=5.3,dpi=150,bg="white")
cat("Saved density comparison in",figures,"\n")
