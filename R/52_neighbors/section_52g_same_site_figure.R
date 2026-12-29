# 52_neighbors/section_52g_same_site_figure.R
# Can sampling noise reverse the direction of a same-CpG comparison?
# Unit: one rank test, a mean product or a pair of neighboring sites.
# Inputs: 51c scale products, 51h ranks, 52c contrasts and 52f exact counts.
# Outputs: 52_neighbors/figures/same_cpg.pdf and tables/{scale_plot.tsv,
# same_cpg.rds}. Working directory: research/R
# Rscript 52_neighbors/section_52g_same_site_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "52_neighbors/tables"
moments <- "51_dyads/tables"
figures <- "52_neighbors/figures"
dir.create(figures,showWarnings=FALSE)
read <- function(file) data.table::fread(file,data.table=FALSE,na.strings="NA")
labels <- c(genes="Genes",ub_gain="H2AK119ub\ngains",frank_Late="Late activity\nreference",atac_loss="ATAC\nlosses")
style <- theme_minimal(base_size=10.7)+theme(legend.position="bottom",legend.title=element_blank(),
         legend.text=element_text(size=9),plot.title=element_text(face="bold",size=11.8),
         panel.grid.minor=element_blank(),plot.margin=margin(8,10,6,6))
zero <- geom_hline(yintercept=0,colour="grey45",linewidth=.4)
warm <- "#985934"
blue <- "#19668a"
red <- "#b84032"

# 1. Within the selected region, rank sites using the 5mCG difference.
# For each ranking compare the high-minus-low 5hmCG difference in the
# same pools to that in the other batch. A dot denotes one assignment.
ranks <- read(file.path(moments,"rank_summary.tsv")) %>%
  filter(panel %in% names(labels),window %in% c("body","core"),sort=="M") %>%
  tidyr::pivot_longer(c(within_H,H),names_to="measurement",values_to="value") %>%
  mutate(group=match(panel,names(labels)),x=group+if_else(measurement=="within_H",-.145,.145),
         point=x+if_else(train_batch==1,-.054,.054))
means <- ranks %>% group_by(panel,group,n,x,measurement) %>%
  summarise(delta=mean(value),assignments=n(),.groups="drop")
stopifnot(all(means$assignments==2),all(between(ranks$value,-12,4.6)))
n_a <- means$n[match(names(labels),means$panel)]
tick_a <- paste0(labels,"\n",format(n_a,big.mark=",",trim=TRUE))
a <- ggplot(means,aes(x,delta,fill=measurement))+
  geom_col(width=.25,alpha=.7)+zero+
  geom_point(data=ranks,aes(point,value),shape=21,colour="white",stroke=.4,size=2.6)+
  scale_x_continuous(breaks=1:4,labels=tick_a)+
  scale_fill_manual(values=c(within_H=warm,H=blue),breaks=c("within_H","H"),
                    labels=c("Same pools","Other batch"))+
  coord_cartesian(ylim=c(-12,4.6))+
  labs(title="A    Rank sites by 5mCG change within each region",
       x=NULL,y="Top − bottom quarter of CpGs\n5hmCG change (points)")+style

# 2. The integer-count release allows a different comparison. Require
# at least two reads per adult pool at the same position for all three
# estimates. Each bar is the mean over eligible regions.
tests <- read(file.path(tables,"site_results.tsv")) %>%
  filter(support=="min2",window %in% c("core","body"),panel %in% names(labels),
         metric %in% c("shared","corrected","cross")) %>%
  mutate(group=match(panel,names(labels)),x=group+.25*(match(metric,c("shared","corrected","cross"))-2))
print(tests[c("panel","n","metric","value")])
stopifnot(nrow(tests)==12,all(between(tests$value,-34,96)))
tick_b <- paste0(labels,"\n",format(tests$n[match(names(labels),tests$panel)],big.mark=",",trim=TRUE))
b <- ggplot(tests,aes(x,value,fill=metric))+
  geom_col(width=.215)+zero+
  scale_fill_manual(values=c(shared=warm,corrected=red,cross=blue),breaks=c("shared","corrected","cross"),
                    labels=c("Shared","Corrected","Disjoint"))+
  scale_x_continuous(breaks=1:4,labels=tick_b)+coord_cartesian(ylim=c(-34,96))+
  labs(title="B    Adjust for the counting effect of shared reads",
       x=NULL,y="Mean product of changes\n(squared percentage points)")+style

# 3. Divide each increment by the cross-batch value after centering.
# These increments use the same dyad weights at all scales. The
# covariance is negative at each scale, so every fraction is positive.
grid <- read(file.path(moments,"fractions_products.tsv.gz")) %>%
  filter(panel=="grid",series=="dyad_weighted",split=="adult_batch")
scales <- c("to_25000","to_5000","to_1000","to_200","to_site")
fields <- c("M2","H2","S2","MH")
parts <- as.matrix(grid[match(scales,grid$component),fields])
denominator <- unlist(grid[grid$component=="across",fields],use.names=FALSE)
fraction <- sweep(100*parts,2,denominator,"/")
stopifnot(all(fraction>0),max(abs(colSums(fraction)-100))<1e-6)
scale_table <- data.frame(scale=scales,fraction,row.names=NULL)
write_precise(scale_table,file.path(tables,"scale_plot.tsv"),9)
print(scale_table)
segments <- scale_table %>% tidyr::pivot_longer(-scale,names_to="metric",values_to="percent") %>%
  group_by(metric) %>% mutate(right=cumsum(percent),left=right-percent,
    y=5-match(metric,fields),light=match(scale,scales)<=3) %>% ungroup()
c_plot <- ggplot(segments)+
  geom_rect(aes(xmin=left,xmax=right,ymin=y-.32,ymax=y+.32,fill=scale))+
  geom_text(data=filter(segments,percent>=8),aes((left+right)/2,y,label=sprintf("%.0f",percent),colour=light),
            fontface="bold",size=3,show.legend=FALSE)+
  scale_colour_manual(values=c("TRUE"="white","FALSE"="#203342"))+
  scale_fill_manual(values=setNames(c("#273443","#2c628e","#207879","#9dccb3","#e3be7b"),scales),
              breaks=scales,labels=c("25 kb","5 kb","1 kb","200 bp","CpG"))+
  scale_y_continuous(breaks=4:1,labels=c("5mCG","5hmCG","Sum","Opposition"))+
  scale_x_continuous(breaks=seq(0,100,25),expand=expansion(mult=c(.01,.01)))+
  labs(title="C    Contributions at successively finer scales",
       y=NULL,x="Share of cross-batch variation or covariance (%)")+style+
  theme(panel.grid=element_blank(),legend.key.width=grid::unit(.75,"lines"),legend.spacing.x=grid::unit(.12,"lines"))

# 4. Two tests within regulatory flanks compare sites within 200 bp
# and with matched total modification. Pair selection uses the other
# adult batch. Vertical bars show chromosome omission intervals.
shown <- c(atac_loss="ATAC\nloss",ac_loss="H3K27ac\nloss",ub_gain="H2Aub\ngain",
           frank_Late="Late\nactivity",atac_gain="ATAC\ngain",ring_gain="RING1B\ngain")
neighbors <- read(file.path(tables,"nearby_splits.tsv.gz")) %>%
  filter(panel %in% names(shown),rule=="near200",window=="flank",metric=="adult_S",
         pair %in% c("batch1","batch2")) %>%
  mutate(x=match(panel,names(shown))+if_else(pair=="batch1",-.105,.105))
stopifnot(nrow(neighbors)==12,all(neighbors$lo>= -1.75 & neighbors$hi<=4.5))
d <- ggplot(neighbors,aes(x,value,colour=pair))+
   zero+geom_errorbar(aes(ymin=lo,ymax=hi),width=.12,linewidth=.65)+geom_point(size=2.5)+
   scale_colour_manual(values=c(batch1=blue,batch2=red),labels=c("Test batch 1","Test batch 2"))+
   scale_x_continuous(breaks=1:6,labels=unname(shown))+coord_cartesian(ylim=c(-1.75,4.5))+
   labs(title="D    Nearby CpGs in the same flank",x=NULL,
        y="High − low control 5hmCG share\nChange in all modified CG (points)")+style

saveRDS(list(ranks=ranks,means=means,tests=tests,segments=segments,neighbors=neighbors),
         file.path(tables,"same_cpg.rds"))
figure <- (a+b)/(c_plot+d)+plot_annotation(
  title="What changes at the same CpG in different DNA pools?",
  subtitle="Each classified observation can carry one of the two labels, 5mCG or 5hmCG. All genotype contrasts subtract control from mutant.",
  caption=paste("A and B show the number of contributing regions. B requires at least two observations per site in every adult pool.",
      "C uses 17,586,817 fixed-grid CpGs. D compares sites within 200 bp. Bars are 95% intervals from chromosome omission.",sep="\n"),
  theme=theme(plot.title=element_text(size=16,face="bold"),plot.subtitle=element_text(size=11),
           plot.caption=element_text(hjust=0,size=9.7),plot.margin=margin(12,14,12,14)))
ggsave(file.path(figures,"same_cpg.pdf"),figure,device=cairo_pdf,width=12.4,height=8.7)
cat("Saved scale fractions, plotted observations and the figure in",figures,"\n")
