# 50_assay_controls/section_50f_control_figures.R
# Is the control discrepancy localized, and does it change the apparent
# association with non-CG modification across libraries?
# Unit: a control position, a read or a library as shown on each axis.
# Inputs: 50a–d and the independent ATAC and H3K27ac junction counts.
# Outputs: 50_assay_controls/figures/{spike_in,regression_check}.pdf and
# tables/{spike_plot,regression_plot}.rds. Working directory: research/R
# Rscript 50_assay_controls/section_50f_control_figures.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "50_assay_controls/tables"
em <- Sys.getenv("BAP1_CONTROL_TABLES",tables)
junction_file <- Sys.getenv("BAP1_JUNCTION_SUMMARY","../investigations/noncg/results/puc19_summary.tsv")
figures <- Sys.getenv("BAP1_CONTROL_FIGURES","50_assay_controls/figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
read_table <- function(name,folder=tables) data.table::fread(file.path(folder,name),data.table=FALSE,na.strings="NA")
palette <- c(ctrl="#126488",mut="#bd4c32")
colours <- scale_colour_manual(values=palette,labels=c(ctrl="Control",mut="Mutant"),name=NULL)
highlight <- annotate("rect",xmin=237,xmax=309,ymin=-Inf,ymax=Inf,fill="#f4b848",alpha=.42)
style <- theme_minimal(base_size=10.5)+theme(panel.grid.minor=element_blank(),
               plot.title=element_text(face="bold",size=11.5),plot.margin=margin(5,10,6,7),
               legend.position="bottom",legend.title=element_blank())
position_axis <- scale_x_continuous("pUC19 coordinate (bp)",breaks=seq(0,2500,500),limits=c(-15,2700))

# 1. Compare the two chemistries at the same strand positions. In
# evoC sum 5mCG calls across libraries and display nonzero positions.
# In EM-seq each point averages relative depth or protection over pools.
evo <- read_table("puc19_cg.tsv.gz") %>% filter(release=="current") %>%
  mutate(genotype=if_else(condition=="control","ctrl","mut")) %>% group_by(genotype,puc19_pos0) %>%
  summarise(calls=sum(mc),.groups="drop") %>% filter(calls>0)
count <- evo %>% group_by(genotype) %>%
  summarise(inside=sum(calls[puc19_pos0>=237 & puc19_pos0<309]),total=sum(calls),.groups="drop")
print(count)
note <- sprintf("%d of %d mutant calls in 72 bp\n%d of %d control calls",
   count$inside[2],count$total[2],count$inside[1],count$total[1])
a <- ggplot(evo,aes(puc19_pos0,calls,col=genotype))+highlight+
  geom_segment(aes(xend=puc19_pos0,y=0,yend=calls),linewidth=.45)+geom_point(size=1.5)+
  annotate("text",x=2660,y=max(evo$calls),label=note,hjust=1,vjust=1,size=3)+
  position_axis+colours+labs(title="A    Apparent 5mCG on unmethylated pUC19",y="Calls across four pools")+
  style+guides(colour="none")
em_positions <- read_table("em_control_calls.tsv.gz",em) %>% group_by(genotype,pos0) %>%
  summarise(relative_depth=mean(relative_coverage),rate=mean(freqC),pools=n(),.groups="drop")
stopifnot(all(em_positions$pools==4))
c_plot <- ggplot(em_positions,aes(pos0,relative_depth,col=genotype))+highlight+
  geom_point(size=.95,alpha=.74)+position_axis+colours+
  labs(title="C    EM-seq coverage at the same sequence",y="Depth / library median")+
  style+guides(colour="none")
d <- ggplot(em_positions,aes(pos0,rate,col=genotype))+highlight+
  geom_point(size=.95,alpha=.74)+position_axis+colours+coord_cartesian(ylim=c(0,106))+
  labs(title="D    EM-seq protection on methylated pUC19",y="Methylated calls (%)")+
  style+guides(colour="none")

# 2. Every gray segment extends a read by the length of each soft clip.
# Read order is by the matching start and end. A two-ended read appears
# once here. No sequence is exported.
reads <- read_table("puc19_reads.tsv.gz") %>% filter(release=="current",junction) %>%
  arrange(start,end) %>% mutate(rank=row_number(),left=start-left_clip,right=end+right_clip)
stopifnot(all(reads$condition=="mutant"),all(reads$left>=115),all(reads$right<=440))
b <- ggplot(reads,aes(y=rank,yend=rank))+highlight+
  geom_segment(aes(x=left,xend=right),colour="#96a4ad",linewidth=.48)+
  geom_segment(aes(x=start,xend=end),colour=palette[["mut"]],linewidth=.68)+
  scale_y_continuous(breaks=c(1,9,17,25,33))+scale_x_continuous(breaks=c(140,190,237,309,360,410))+
  coord_cartesian(xlim=c(115,440))+
  labs(title="B    Shared boundaries in mutant reads",x="Coordinate (bp) and clipped bases in gray",
       y="Mutant evoC read")+style

# 3. Connect three measurements of each library. The ten-base padding
# was chosen after inspecting the depth profile. EM-seq site masks and
# exclusion of individual evoC reads are distinct interventions.
em_labels <- c("full","remove_dyads","pad_10")
evo_labels <- c("all_sites","exclude_junctions","mask_72bp")
em_samples <- read_table("em_mask_samples.tsv",em) %>% filter(mask %in% em_labels) %>%
  mutate(x=match(mask,em_labels)+if_else(genotype=="ctrl",-.057,.057))
evo_samples <- read_table("puc19_samples.tsv") %>% filter(release=="current",filter %in% evo_labels) %>%
  mutate(genotype=if_else(condition=="control","ctrl","mut"),
         x=match(filter,evo_labels)+if_else(genotype=="ctrl",-.057,.057))
stopifnot(all(between(em_samples$rate_pct,77,101)),all(between(evo_samples$modc_pct,.035,.21)))
e <- ggplot(em_samples,aes(x,rate_pct,col=genotype,group=sample))+
  geom_line(linewidth=.55,alpha=.65)+geom_point(size=2)+colours+
  scale_x_continuous(breaks=1:3,labels=c("All 346","330 outside\n8 CpG pairs","326 outside\npadded region"))+
  coord_cartesian(ylim=c(77,101),xlim=c(.64,3.38))+
  labs(title="E    EM-seq protection by library",x=NULL,y="Methylated CpGs (%)")+style
f <- ggplot(evo_samples,aes(x,modc_pct,col=genotype,group=sample_id))+
  geom_line(linewidth=.55,alpha=.65)+geom_point(size=2)+colours+
  scale_x_continuous(breaks=1:3,labels=c("All reads","Omit junction\nreads","Omit 72 bp"))+
  coord_cartesian(ylim=c(.035,.21),xlim=c(.64,3.38))+
  labs(title="F    Apparent evoC error by library",x=NULL,y="Modified calls (%)")+style+guides(colour="none")
other <- data.table::fread(junction_file,data.table=FALSE)
stopifnot(nrow(other)==20,all((other$junction20>0)==(other$genotype=="mut")))
support <- other %>% group_by(genotype,assay) %>%
  summarise(total=n(),positive=sum(junction20>0),pairs=sum(junction20),distinct=sum(junction20_unique),.groups="drop")
print(support)
saveRDS(list(calls=evo,counts=count,junctions=reads,em=em_positions,em_samples=em_samples,
             evo_samples=evo_samples,support=support),file.path(em,"spike_plot.rds"))
caption <- sprintf("Matching junctions in other assays appeared in %d/%d mutant libraries and %d/%d controls.",
   sum(other$genotype=="mut" & other$junction20>0),sum(other$genotype=="mut"),
   sum(other$genotype=="ctrl" & other$junction20>0),sum(other$genotype=="ctrl"))
spike <- wrap_plots(a,b,c_plot,d,e,f,ncol=2,guides="collect")+
  plot_annotation(title="A 72 bp segment distorts two methylation controls",
     subtitle="Orange marks the interval shared by the evoC junctions. The controls have opposite expected methylation states.",
     caption=paste(caption,"Each line follows one library. The extra 10 bp in E were chosen after inspection.",sep="\n"),
     theme=theme(plot.title=element_text(face="bold",size=16),plot.subtitle=element_text(size=11),
                 plot.caption=element_text(hjust=0,size=10),plot.margin=margin(12,14,12,14))) &
  theme(legend.position="bottom")
ggsave(file.path(figures,"spike_in.pdf"),spike,device=cairo_pdf,width=11.5,height=10.1)

# 4. Hold genomic measurements fixed and refit the two regressions.
# A four-panel plot allows the range of apparent control error to
# shrink without rescaling the x-axis or hiding a library.
selected <- c("all_sites","exclude_junctions")
points <- read_table("regression_values.tsv") %>% filter(filter %in% selected) %>%
  tidyr::pivot_longer(c(chg_pct,chh_pct),names_to="context",values_to="percent") %>%
  mutate(context=sub("_pct$","",context),genotype=if_else(condition=="control","ctrl","mut"))
lines <- read_table("regression.tsv") %>% filter(omitted=="none",filter %in% selected) %>%
  inner_join(points %>% group_by(filter,context) %>% summarise(low=min(error_pct),high=max(error_pct),
             corr2=cor(error_pct,percent)^2,.groups="drop"),by=c("filter","context"),relationship="one-to-one") %>%
  mutate(y=intercept+slope*low,yend=intercept+slope*high)
stopifnot(max(abs(lines$r2-lines$corr2))<1e-7)
saveRDS(list(points=points,lines=lines),file.path(em,"regression_plot.rds"))
draw_line <- function(marker,variant,title,limits) {
  z <- points[points$context==marker & points$filter==variant,]
  ab <- lines[lines$context==marker & lines$filter==variant,]
  stopifnot(nrow(z)==8,all(between(z$percent,limits[1],limits[2])),all(between(z$error_pct,.045,.208)))
  ggplot(z,aes(error_pct,percent,col=genotype))+
    geom_segment(data=ab,aes(x=low,xend=high,y=y,yend=yend),inherit.aes=FALSE,linewidth=.65,colour="grey35")+
    geom_point(size=2.9)+colours+
    annotate("text",x=.206,y=limits[1]+.04*diff(limits),label=sprintf("R² = %.3f",ab$r2),
             hjust=1,vjust=0,size=3.7,fontface="bold")+
    coord_cartesian(xlim=c(.045,.208),ylim=limits)+
    labs(title=title,x="pUC19 modified calls (%)",y=paste("Autosomal",toupper(marker),"(%)"))+style
}
p1 <- draw_line("chg",selected[1],"A    Original control",c(.60,.697))
p2 <- draw_line("chg",selected[2],"B    Without junction reads",c(.60,.697))
p3 <- draw_line("chh",selected[1],"C    Original control",c(.837,.928))
p4 <- draw_line("chh",selected[2],"D    Without junction reads",c(.837,.928))
figure <- wrap_plots(p1,p2,p3,p4,ncol=2,guides="collect")+
  plot_annotation(title="The original non-CG correlation depends on 33 reads",
   subtitle="Each point is one adult evoC pool. The same genomic measurements appear in both columns.",
   caption="Only the control error is recalculated. These fits cannot validate non-CG calls in the genome.",
   theme=theme(plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=11),
          plot.caption=element_text(hjust=0,size=10),plot.margin=margin(12,14,12,14))) & theme(legend.position="bottom")
ggsave(file.path(figures,"regression_check.pdf"),figure,device=cairo_pdf,width=9.6,height=7.4)
cat("Saved both control figures in",figures,"\n")
