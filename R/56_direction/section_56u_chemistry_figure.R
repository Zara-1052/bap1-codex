# 56_direction/section_56u_chemistry_figure.R
# Which chemical measurement accounts for the smaller gap in older normal cerebellum?
# Unit: one animal, an age mean or a chromosome interval on a fixed CpG population.
# Inputs: 56n chemical contrasts on the primary He comparison. Positions shared across assays.
# Outputs: 56_direction/figures/chemistry_age.pdf and .png, figure_age_chemistry.tsv,
# age_points.tsv, age_means.tsv and age_gaps.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56u_chemistry_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
folder <- "56_direction/figures"
dir.create(folder,showWarnings=FALSE)
table <- read.delim("56_direction/tables/channels.tsv.gz")
forms <- c("T","H","T_minus_H")
stages <- c("W7","W79")
sides <- c("favored","other")
colors <- c(favored="#145679",other="#AD5729")
inks <- c(T="#283243",H="#007B69",T_minus_H="#7A4DA1")
ink <- "#1B293A"

# 1. Enforce common support before subtraction. T and H come from two
# assays. A smaller T-minus-H gap can coexist with a positive H gap.
matched <- filter(table,support=="primary",group=="gain",class_name=="both",form %in% forms)
values <- matched %>% select(position,sample,form,value) %>%
   tidyr::pivot_wider(names_from=form,values_from=value)
stopifnot(n_distinct(matched$n_min)==1L,n_distinct(matched$n_max)==1L,
          max(abs(values$T-values$H-values$T_minus_H))<1e-7)
print(filter(values,position=="gap"))
write_precise(matched,file.path(folder,"figure_age_chemistry.tsv"))

# 2. A point belongs to one mouse. A line connects two age means
# computed from different animals. Verify those equal-mouse averages.
points <- matched %>% filter(position %in% sides,grepl("_[12]$",sample)) %>%
   mutate(age=sub("_.*","",sample),mouse=as.integer(sub(".*_","",sample)),
          x=match(age,stages)-1+if_else(position=="favored",-.045,.045)+if_else(mouse==1L,-.024,.024))
observed <- points %>% group_by(age,position,form) %>% summarise(observed=mean(value),.groups="drop")
means <- matched %>% filter(position %in% sides,sample %in% stages) %>%
   left_join(observed,by=c("sample"="age","position","form"),relationship="one-to-one") %>%
   mutate(x=match(sample,stages)-1+if_else(position=="favored",-.045,.045),
          label_x=x+if_else(sample=="W7",-.099,.099),align=as.numeric(sample=="W7"),
          label_y=value+if_else(sample=="W79" & position=="favored",c(T=.45,H=0,T_minus_H= -.15)[form],0),
          label=sprintf("%.1f",value))
stopifnot(nrow(points)==24,nrow(means)==12,max(abs(means$value-means$observed))<1e-9)
write_precise(points,file.path(folder,"age_points.tsv"))
write_precise(means,file.path(folder,"age_means.tsv"))
look <- theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
   panel.grid.major.y=element_line(colour="#DCE4EB",linewidth=.34),axis.title.x=element_blank(),
   axis.title.y=element_text(colour=ink),axis.text=element_text(colour=ink),
   plot.title=element_text(size=13,colour=ink,face="bold",margin=margin(b=9)),
   plot.margin=margin(11,14,11,8),legend.position="inside",legend.position.inside=c(.01,.995),
   legend.justification=c(0,1),legend.direction="horizontal",legend.text=element_text(size=9.3),
   legend.margin=margin(0,0,0,0))
plot_strands <- function(mark,title,limits) {
  data <- filter(means,form==mark)
  individual <- filter(points,form==mark)
  ggplot(data,aes(x,value,colour=position))+
    geom_line(linewidth=.67)+geom_segment(aes(x=x-.065,xend=x+.065,yend=value),linewidth=.8,show.legend=FALSE)+
    geom_point(data=individual,size=2.3,show.legend=FALSE)+
    geom_text(aes(label_x,label_y,label=label,hjust=align),size=3.45,fontface="bold",show.legend=FALSE)+
    scale_colour_manual(NULL,values=colors,breaks=sides,labels=c("Favored strand","Opposite strand"))+
    scale_x_continuous(breaks=0:1,labels=c("7 weeks","79 weeks"))+
    coord_cartesian(xlim=c(-.46,1.47),ylim=limits,expand=FALSE)+
    labs(title=title,y="Mean across CpGs (%)")+look
}
A <- plot_strands("T","A    Total modified CG by WGBS",c(54,75.6))
B <- plot_strands("H","B    5hmCG by TAB-seq",c(13,29.8))
C <- plot_strands("T_minus_H","C    5mCG estimated by WGBS minus TAB",c(39.5,52.6))

# 3. The age-specific intervals condition on the two observed animals.
# For a test of the age difference itself use W_age and the six label
# assignments in 56n. Keep separate bars for the two observed ages.
gaps <- matched %>% filter(position=="gap",sample %in% stages) %>%
   mutate(x=match(form,forms)-1+if_else(sample=="W7",-.133,.133),
       y=if_else(value>=0,hi+.32,lo-.32),align=as.numeric(value<0),
       label=sub("-","−",sprintf("%+.1f",value),fixed=TRUE))
write_precise(gaps,file.path(folder,"age_gaps.tsv"))
D <- ggplot(gaps,aes(x,value))+
   geom_col(aes(fill=form,alpha=sample),width=.115)+
   geom_linerange(aes(ymin=lo,ymax=hi),colour=ink,linewidth=.5)+
   geom_hline(yintercept=0,linetype=2,colour="#526678",linewidth=.35)+
   geom_text(aes(y=y,label=label,vjust=align,colour=form),fontface="bold",size=3.4)+
   scale_colour_manual(values=inks,guide="none")+scale_fill_manual(values=inks,guide="none")+
   scale_alpha_manual(NULL,values=c(W7=1,W79=.46),labels=c("7 weeks","79 weeks"),
                      guide=guide_legend(override.aes=list(fill=ink)))+
   scale_x_continuous(breaks=0:2,labels=c("WGBS","TAB","WGBS − TAB"))+
   scale_y_continuous(breaks=seq(-4,10,2))+coord_cartesian(xlim=c(-.5,2.5),ylim=c(-5.6,11.45),expand=FALSE)+
   labs(title="D    Difference between strands",y="Favored − opposite (points)")+
   look+theme(legend.justification=c(1,1),legend.position.inside=c(.99,.995))
n <- format(c(matched$n_min[1],matched$n_max[1]),big.mark=",",trim=TRUE)
caption <- paste("Points are mice. Lines connect age means. D shows chromosome omission intervals.",
   paste0("All assays share ",n[1],"–",n[2]," CpGs in normal-gain regions across four overlapping control selections."),
   "WGBS minus TAB can be negative at individual sites. Age differences do not measure reaction rates.",sep="\n")
figure <- ((A+B)/(C+D))+plot_annotation(
  title="The opposite strand gains more modification between 7 and 79 weeks",
  subtitle="Normal mouse cerebellum   •   Two males per age in He et al.   •   DNMT3A and TET biochemical scores favor the same strand.",
  caption=caption,theme=theme(plot.title=element_text(size=17.5,face="bold",colour=ink),
    plot.subtitle=element_text(size=11,colour="#526678"),plot.margin=margin(14,16,16,16),
    plot.caption=element_text(hjust=0,size=10,lineheight=1.2,colour="#526678")))
ggsave(file.path(folder,"chemistry_age.pdf"),figure,width=13,height=9.25,device=cairo_pdf)
ggsave(file.path(folder,"chemistry_age.png"),figure,width=13,height=9.25,dpi=160)
cat("Saved four panels, individual levels and gap intervals in",folder,"\n")
