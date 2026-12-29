# 29_methyl/section_29mr20_figure.R
# Do larger methylation responses predict the same directions for H3K27me3 and nuclear RNA?
# Unit    a balanced arm, a difference between genotype responses or an individual RNA library
# Inputs  29mr19 saved plot tables
# Outputs 29_methyl/figures/ methyl_groups.pdf and methyl_groups.png
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr20_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
inputs <- "29_methyl/tables"
out <- "29_methyl/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
groups <- fread(file.path(inputs,"methyl_plot_groups.tsv"),colClasses=list(character="label"))
contrasts <- fread(file.path(inputs,"methyl_plot_contrasts.tsv"))
positions <- fread(file.path(inputs,"methyl_plot_positions.tsv"))
age <- fread(file.path(inputs,"methyl_plot_age.tsv"))
ink <- "#142C41"
quiet <- "#455968"
lower <- "#1F516C"
higher <- "#BD5913"
style <- theme_minimal(base_family="DejaVu Sans",base_size=11.5)+
  theme(plot.title.position="plot",plot.title=element_text(size=13,face="bold",colour=ink),
        plot.subtitle=element_text(size=10.2,colour=quiet,margin=margin(b=8)),
        axis.text=element_text(colour=ink),axis.title=element_text(size=10.5,colour=ink),
        legend.title=element_blank(),legend.position="bottom",legend.margin=margin(0,0,0,0),
        panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
        panel.grid.major.y=element_line(colour="#DCE6ED",linewidth=.4),plot.margin=margin(10,14,9,14))

# 29mr20.1  Hold K36me2 change on the same axis in both panels ----
response <- function(name,title,description,axis,limits,ticks) {
  d <- groups[measurement==name]
  ggplot(d,aes(x,estimate,colour=me1,group=me1))+
    geom_line(linewidth=1)+geom_point(aes(fill=me1),shape=21,size=3.8,colour="white",stroke=.7)+
    geom_text(aes(x=x+ifelse(x==0,-.15,.15),label=label),size=3.8,fontface="bold",show.legend=FALSE)+
    scale_colour_manual(values=c(Lower=lower,Higher=higher),breaks=c("Lower","Higher"),
        labels=c("Lower H3K27me1 change","Higher H3K27me1 change"))+
    scale_fill_manual(values=c(Lower=lower,Higher=higher),guide="none")+
    scale_x_continuous(limits=c(-.48,1.48),breaks=0:1,labels=c("Lower","Higher"))+
    scale_y_continuous(limits=limits,breaks=ticks)+
    labs(title=title,subtitle=description,x="H3K36me2 change",y=axis)+style
}
a <- response("adult","A   Adult H3K27me3 gains are smaller at higher changes",
  "4,001 bp around each summit, four libraries per genotype.","Mean change in log2 signal",
  c(.42,1.12),seq(.5,1.1,.2))
b <- response("rna_25kb","B   Nuclear RNA shows opposite associations",
  "25 kb bins containing the summits, four reserved libraries per genotype.","Mean change in log2 CPM",
  c(-.445,-.105),c(-.4,-.3,-.2))

# 29mr20.2  Present the two average effects and all measured RNA scores ----
contrasts[,y:=match(measurement,c("gene_RNA","rna_25kb","adult"))-1L+ifelse(contrast=="M_average",.135,-.135)]
c_panel <- ggplot(contrasts,aes(estimate,y,colour=contrast))+
  geom_vline(xintercept=0,colour=quiet,linewidth=.5)+
  geom_segment(aes(x=lower,xend=upper,yend=y),linewidth=1,lineend="round")+
  geom_point(aes(fill=contrast),shape=21,colour="white",size=3.4,stroke=.6)+
  scale_colour_manual(values=c(M_average=higher,K_average=lower),breaks=c("M_average","K_average"),
                      labels=c("Higher − lower H3K27me1","Higher − lower H3K36me2"))+
  scale_fill_manual(values=c(M_average=higher,K_average=lower),guide="none")+
  scale_y_continuous(breaks=0:2,labels=c("Gene RNA","25 kb RNA","H3K27me3"),limits=c(-.47,2.47))+
  scale_x_continuous(breaks=(-3:1)/10,labels=scales::label_number(accuracy=.1),limits=c(-.35,.19))+
  labs(title="C   Difference in response for each mark",
     subtitle="Average over both levels of the other mark. Bars show 95% library intervals.",
     x="Difference in genotype effect, log2 units",y=NULL)+style+
  theme(panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour="#DCE6ED",linewidth=.4))
bars <- unique(positions[,.(at,condition,average)])
d_panel <- ggplot(positions,aes(x,observed,fill=condition))+
  geom_segment(data=bars,aes(x=at-.108,xend=at+.108,y=average,yend=average),inherit.aes=FALSE,
               colour=ink,linewidth=.65)+
  geom_point(shape=21,size=3.2,colour="white",stroke=.5)+
  geom_text(data=age[!is.na(x)],aes(x=x,y=.047,label=label),inherit.aes=FALSE,
            fontface="bold",size=3.9,colour=ink)+
  scale_fill_manual(values=c(ctrl="#187568",mut="#933664"),labels=c("Control","Mutant"))+
  scale_x_continuous(breaks=0:1,labels=c("P11–12 (5 per group)","Adult (4 per group)"),limits=c(-.42,1.42))+
  scale_y_continuous(limits=c(-.34,.081),breaks=seq(-.3,0,.1))+
  labs(title="D   Lower H3K27me1 with higher H3K36me2",
       subtitle="Gene RNA in this group minus the converse. Each point is one library.",
       x=age[is.na(x),label],y="Gene RNA contrast, log2 units")+style
figure <- (a+b)/(c_panel+d_panel)+
  plot_annotation(title="H3K27me1 and H3K36me2 changes distinguish RNA and H3K27me3 responses",
    subtitle="Adult mutant minus control at 4,752 active H2AK119ub gains. Matching includes local H2AK119ub and H3K27ac.",
    caption=paste("Gene RNA uses one intragenic summit for each of 760 expressed genes. Δ is the adjusted mutant-minus-control contrast.",
       "Higher and lower refer to the median change in each assignment. Even a smaller loss can fall above the median.",
       "These exploratory comparisons use bulk tissue. The associations do not establish a causal sequence.",sep="\n"),
    theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(size=17,face="bold",colour=ink),
       plot.subtitle=element_text(size=12,colour=quiet),plot.caption=element_text(hjust=0,size=10,colour=quiet),
       plot.margin=margin(16,19,16,19)))
ggsave(file.path(out,"methyl_groups.pdf"),figure,device=cairo_pdf,width=15.5,height=10.4,bg="white")
ggsave(file.path(out,"methyl_groups.png"),figure,width=15.5,height=10.4,dpi=160,bg="white")
cat("Saved both formats in",out,"\n")
