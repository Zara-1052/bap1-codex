# 57_em/section_57j_strand_figure.R
# Can a smaller strand difference accompany opposite changes in total modification?
# Unit: an adult library or an adult matched pair, averaged across its two screens.
# Inputs: 57c coverage, 57d continuous slopes, 57h observations and 57i side estimates.
# Outputs: 57_em/figures/strand_change.{pdf,png}, figure_{coefficients,strands}.tsv,
# point coordinates in points.tsv, summaries in means.tsv and labels.tsv.
# Working directory: research/R
# Rscript 57_em/section_57j_strand_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("57_em/strand_model.R")
folder <- "57_em/figures"
dir.create(folder,showWarnings=FALSE)
old_groups <- c("gain","stable","loss")
groups <- c("gain_KR","gain_neither_noac","gain_Aclow","loss_ac_loss")
fields <- c("ctrl_high","ctrl_low","mut_high","mut_low","high_change","low_change",
            "gap_change","ctrl_gap","mut_gap","mean_change")
read_measure <- function(name) data.table::fread(file.path(em_tables,paste0(name,".tsv.gz")),data.table=FALSE)
ink <- "#1B293A"
colors <- c(ctrl="#18608A",mut="#B7462F",high="#005E62",low="#B15314")

# 1. The unthresholded slope uses every eligible CpG covered on both
# sides of that library. Display the numerator of the genotype contrast
# in points per one oriented DNMT3A score SD.
support <- read_measure("support") %>% filter(coverage=="each1") %>%
   group_by(group) %>% summarise(min_n=min(measured),max_n=max(measured))
slopes <- read_measure("effects") %>%
   filter(group %in% old_groups,coverage=="each1",response=="strand_T",term=="A") %>%
   left_join(support,by="group",relationship="many-to-one")
stopifnot(nrow(slopes)==9,all(slopes$min_n>0))
print(slopes[,c("group","effect","min_n","max_n","value",pair_labels)])
write_precise(slopes,file.path(folder,"figure_coefficients.tsv"))

# 2. For the next two panels require the same CpGs in every library
# and a strong preference. Check each pair directly against 57h.
observations <- read_measure("sides_observed") %>%
   filter(group %in% c("gain",groups),method=="strong",rule=="all3")
numbers <- observations %>% group_by(group) %>% summarise(min_n=min(sites),max_n=max(sites))
side <- read_measure("sides") %>%
   filter(group %in% c("gain",groups),method=="strong",rule=="all3",measure %in% fields) %>%
   left_join(numbers,by="group",relationship="many-to-one")
stopifnot(nrow(observations)==40,nrow(side)==50,!anyDuplicated(observations[c("group","pair","screen")]))
for (i in seq_len(nrow(side))) {
  x <- observations[observations$group==side$group[i],]
  pair_mean <- tapply(x[[side$measure[i]]],x$pair,mean)[pair_labels]
  stopifnot(all(table(x$pair)==2),max(abs(pair_mean-unlist(side[i,pair_labels])))<1e-8,
            abs(mean(pair_mean)-side$estimate[i])<1e-8)
}
print(side %>% filter(measure %in% c("gap_change","mean_change")) %>%
   select(group,measure,min_n,max_n,estimate,pool_lo,pool_hi))
write_precise(side,file.path(folder,"figure_strands.tsv"))

# 3. Keep the four points in male batch 1, male batch 2, female batch 1,
# female batch 2 order. The three y axes have different biological units.
a <- slopes %>% filter(effect!="mut_minus_ctrl") %>%
   mutate(panel="A",series=effect,mid=match(group,old_groups)-1+if_else(series=="ctrl",-.15,.15),
          label_y=pmax(M1,M2,F1,F2)+.165,label_x=mid,h=.5,v=0,label=sprintf("%.2f",value))
b <- side %>% filter(group=="gain",measure %in% fields[1:4]) %>%
   mutate(panel="B",series=sub(".*_","",measure),mid=as.numeric(startsWith(measure,"mut")),
          value=estimate,label_y=value,label_x=mid+if_else(mid==0,-.12,.12),
          h=1-mid,v=.5,label=sprintf("%.2f",value))
signed <- function(x) sub("-","−",sprintf("%+.2f",x),fixed=TRUE)
c_data <- side %>% filter(group %in% groups,measure %in% c("high_change","low_change")) %>%
   mutate(panel="C",series=sub("_.*","",measure),column=match(group,groups)-1,
          mid=column+if_else(series=="high",-.175,.175),value=estimate,
          bottom=pmin(pool_lo,M1,M2,F1,F2),top=pmax(pool_hi,M1,M2,F1,F2),
          label_x=mid,label_y=case_when(column==1 & series=="low" ~ -1.55,
              column==1 ~ -5.1,column==3 ~ bottom-.92,value<0 ~ bottom-.87,TRUE ~ top+.87),
          h=.5,v=if_else(column==2,0,1),label=signed(value))
means <- bind_rows(a,b,c_data) %>% select(panel,group,series,mid,value,pool_lo,pool_hi,
        label_x,label_y,h,v,label,all_of(pair_labels))
points <- means %>% tidyr::pivot_longer(all_of(pair_labels),names_to="pair",values_to="observed") %>%
   mutate(x=mid+seq(-.078,.078,length.out=4)[match(pair,pair_labels)],sex=substr(pair,1,1))
labels_a <- slopes %>% filter(effect=="mut_minus_ctrl") %>%
   transmute(panel="A",x=match(group,old_groups)-1,y=-.34,label=paste("Δ",signed(value)))
labels_b <- b %>% group_by(series) %>% summarise(panel="B",x=.5,y=mean(value)+.45,
                      label=signed(value[mid==1]-value[mid==0]))
labels_c <- side %>% filter(group %in% groups,measure=="gap_change") %>%
   transmute(panel="C",x=match(group,groups)-1,y=21,label=paste("Δ gap",signed(estimate)))
write_precise(points,file.path(folder,"points.tsv"))
write_precise(means,file.path(folder,"means.tsv"))
write_precise(bind_rows(labels_a,labels_b,labels_c),file.path(folder,"labels.tsv"))

# 4. Draw the continuous comparison first. Mean bars use the same
# centers as the points. Only panel C uses the interval across pairs.
pool_layers <- function(id,legend) {
  d <- filter(means,panel==id)
  p <- filter(points,panel==id)
  list(geom_segment(data=d,aes(x=mid-.107,xend=mid+.107,y=value,yend=value,colour=series),linewidth=.65),
       geom_point(data=p,aes(x,observed,shape=sex,fill=series),size=2.45,colour="white",stroke=.3),
       geom_text(data=d,aes(label_x,label_y,hjust=h,vjust=v,label=label,colour=series),
                 size=3.4,fontface="bold",show.legend=FALSE),
       scale_shape_manual(values=c(M=21,F=22),guide="none"),
       scale_colour_manual(values=colors,guide="none"),
       scale_fill_manual(values=colors,breaks=names(legend),labels=legend,name=NULL,
                         guide=if (id=="C") "none" else guide_legend(override.aes=list(shape=21,size=3.6))),
       theme_minimal(base_size=11.5),theme(panel.grid.minor=element_blank(),
          panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour="#D9E1E9",linewidth=.35),
          axis.title.x=element_blank(),axis.text=element_text(colour=ink),
          axis.title.y=element_text(colour=ink,margin=margin(r=7)),plot.margin=margin(8,12,7,6),
          plot.title=element_text(face="bold",size=12.7,colour=ink,margin=margin(b=10)),
          legend.position="inside",legend.position.inside=c(.99,.995),legend.justification=c(1,1),
          legend.direction="horizontal",legend.text=element_text(size=9.4),legend.margin=margin(0,0,0,0)))
}
zero <- geom_hline(yintercept=0,linetype=2,linewidth=.34,colour="#566879")
A <- ggplot()+zero+pool_layers("A",c(ctrl="Control",mut="Bap1 mutant"))+
   geom_text(data=labels_a,aes(x,y,label=label),size=3.4,fontface="bold",colour=ink)+
   scale_x_continuous(breaks=0:2,labels=c("Normal gain","Stable","Normal loss"))+
   scale_y_continuous(breaks=0:4)+coord_cartesian(xlim=c(-.53,2.54),ylim=c(-.55,4.95),expand=FALSE)+
   labs(title="A    The slope weakens most at normal gains",y="Strand difference per score SD (points)")

# 5. The lines join group averages. Connecting individuals across
# genotypes would imply repeated measurements of the same animal.
link <- b %>% group_by(series) %>% summarise(x=.1,xend=.9,
             y=.9*value[mid==0]+.1*value[mid==1],yend=.1*value[mid==0]+.9*value[mid==1])
B <- ggplot()+geom_segment(data=link,aes(x,y,xend=xend,yend=yend,colour=series),linewidth=.74)+
   pool_layers("B",c(high="Favored",low="Opposite"))+
   geom_text(data=labels_b,aes(x,y,label=label,colour=series),vjust=0,fontface="bold",size=3.4)+
   annotate("text",x=.5,y=66.85,label=sprintf("≥%s CpGs with a strong preference",
     format(b$min_n[1],big.mark=",")),colour="#526678",size=3.1)+
   scale_x_continuous(breaks=0:1,labels=c("Adult control","Adult Bap1 mutant"))+
   scale_y_continuous(breaks=seq(68,78,2))+coord_cartesian(xlim=c(-.39,1.39),ylim=c(66.25,79.7),expand=FALSE)+
   labs(title="B    The favored strand loses more at gains",y="Modified CG on each strand (%)")

# 6. The two lower-acetylation columns represent different normal
# trajectories. Separate them visually and show the minimum support.
n <- numbers$min_n[match(groups,numbers$group)]
names_c <- paste0(c("Higher H3K4me3\nand RING1B","None of these\nthree changes¹",
                    "Lower H3K27ac","Lower H3K27ac"),"\n≥",format(n,trim=TRUE,big.mark=",")," CpGs")
C <- ggplot()+annotate("rect",xmin=2.5,xmax=3.54,ymin=-19,ymax=27.5,fill="#EAF0F6",alpha=.6)+zero+
   geom_linerange(data=c_data,aes(mid,ymin=pool_lo,ymax=pool_hi,colour=series),linewidth=.65)+
   pool_layers("C",c(high="Favored",low="Opposite"))+
   geom_text(data=labels_c,aes(x,y,label=label),colour=ink,fontface="bold",size=3.4)+
   annotate("text",x=c(1,3),y=24.9,label=c("Normal gain","Normal loss"),colour="#526678",fontface="bold",size=3.8)+
   scale_x_continuous(breaks=0:3,labels=names_c)+scale_y_continuous(breaks=seq(-15,20,5))+
   coord_cartesian(xlim=c(-.54,3.54),ylim=c(-19,27.5),expand=FALSE)+
   labs(title="C    The gap can narrow as total modification falls or rises",y="Mutant − control (points)")
caption <- paste("Circles show male pools and squares female pools. Batch 1 appears first within sex. C shows 95% t intervals for four matched differences.",
   "A uses a continuous preference score. B and C require a DNMT3A difference ≥2 SD and at least three observations per strand in all eight pools.",
   "¹ Neither H3K4me3 nor RING1B meets the increase screen and H3K27ac does not meet the decrease screen. The first and third groups exclude their overlap.",sep="\n")
figure <- ((A+B)/C)+plot_layout(heights=c(1,1.1))+plot_annotation(
  title="Bap1 loss narrows the strand gap at sites of normal CG gain",
  subtitle="Adult cerebellar EM-seq   •   Four pools per genotype   •   Separate controls define gains or losses of ≥20 points and stability within 5 points",
  caption=caption,theme=theme(plot.title=element_text(size=18,colour=ink,face="bold"),
        plot.subtitle=element_text(size=10.8,colour="#526678",margin=margin(b=8)),
        plot.caption=element_text(size=9.6,hjust=0,colour="#526678",lineheight=1.23,margin=margin(t=11)),
        plot.margin=margin(15,15,15,15)))
ggsave(file.path(folder,"strand_change.pdf"),figure,width=12.9,height=9.2,device=cairo_pdf)
ggsave(file.path(folder,"strand_change.png"),figure,width=12.9,height=9.2,dpi=160)
cat("Saved",nrow(points),"pool points and three panels in",folder,"\n")
