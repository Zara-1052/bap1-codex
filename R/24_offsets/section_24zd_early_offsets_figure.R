# 24_offsets/section_24zd_early_offsets_figure.R
# Does correcting the run membership give the same answer as moving
# an already normalized library from one antibody group to the other?
# Unit is one genotype comparison by proposed early mark and calibration.
# Inputs are 24zc recalculated track offsets.
# Outputs are tables/identity/figure.tsv and figures/early_offsets.pdf.
# Working directory is research/R
# Rscript 24_offsets/section_24zd_early_offsets_figure.R

library(data.table)
library(ggplot2)
setDTthreads(1L)
source("shared/precision.R")
out <- "24_offsets/tables/identity"
figures <- "24_offsets/figures"
dir.create(figures,showWarnings=FALSE)
comparisons <- fread(file.path(out,"repeat_offsets.tsv"))
labels <- c(recorded="Recorded labels",exchange="Exchange",exclude="Exclusion")
method_names <- c(input="Immediate input",fixed="Fixed plot scale",repeated="Recalculate p99")
colors <- c(input="#737981",fixed="#AA4A23",repeated="#006B70")

# 24zd.1  Compare the two operations at fixed genomic support ----
# Control 1 remains the percentile reference for each mark. All offsets
# are log2 ratios of mean autosomal totals, using bins with at least
# 25 non-N bases in the laboratory reference.
plot_table <- melt(comparisons,id.vars=c("version","mark","n_ctrl","n_mut"),
                   measure.vars=c("input","fixed","repeated"),variable.name="calibration",
                   value.name="offset")
plot_table[,mark_label:=ifelse(mark=="zac","H2A.Zac","H2A.Zub")]
plot_table[,method:=factor(calibration,levels=names(method_names))]
plot_table[,location:=match(version,rev(names(labels)))+c(.18,0,-.18)[as.integer(method)]]
write_precise(plot_table,file.path(out,"figure.tsv"))
print(plot_table[,.(mark,version,calibration,offset)])

# 24zd.2  A negative value means less integrated signal in the mutant ----
p <- ggplot(plot_table,aes(offset,location,color=method))+
  geom_vline(xintercept=0,linewidth=.35,color="#737981")+
  geom_segment(aes(x=0,xend=offset,yend=location),linewidth=.6)+
  geom_point(size=2.1)+
  geom_text(aes(label=sprintf("%+.3f",offset),hjust=ifelse(offset<0,1.24,-.24)),
            show.legend=FALSE,size=3.1)+
  facet_wrap(~mark_label,nrow=1L)+
  scale_x_continuous(breaks=seq(-.4,.4,.2),limits=c(-.52,.67))+
  scale_y_continuous(breaks=1:3,labels=rev(unname(labels)),limits=c(.6,3.4))+
  scale_color_manual(values=colors,labels=unname(method_names))+
  labs(title="Early histone-variant totals depend on two antibody labels",
       subtitle="The exchange and exclusion are sensitivity analyses. Totals use autosomal 50 bp bins with ≥25 non-N bases.",
       x="Log2 ratio of mutant to control mean signal totals",y=NULL,color=NULL,
       caption="Four controls per mark. Four mutants as recorded or exchanged, three after exclusion.")+
  theme_minimal(base_size=11)+
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        strip.text=element_text(face="bold"),axis.text.y=element_text(color="#303841"),
        plot.title=element_text(face="bold",size=14),plot.subtitle=element_text(size=10),
        legend.position="bottom",plot.caption=element_text(hjust=0,color="#515861"))
ggsave(file.path(figures,"early_offsets.pdf"),p,width=9.1,height=5.3,device=grDevices::cairo_pdf)
cat("Saved",file.path(figures,"early_offsets.pdf"),"\n")

