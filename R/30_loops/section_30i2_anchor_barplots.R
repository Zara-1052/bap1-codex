# 30_loops/section_30i2_anchor_barplots.R
# Did the changing loop selection alter the two anchor panels?
# Unit  one arm occurrence in Figure 2C and one loop within a class in 2F
# Inputs  30i arm counts by direction and loop counts by class
# Outputs  tables/{arm_bars,fate_bars}.tsv and figures/anchor_panels.pdf
# Working directory  research/R. Rscript 30_loops/section_30i2_anchor_barplots.R

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
out <- "30_loops/tables"
figure <- "30_loops/figures/anchor_panels.pdf"
selections <- c(historical="Earlier ranking",lab="Later lab file",finest="Finest with BED correction")
categories <- c(Active_Promoter="#4e79a7", Bivalent_Promoter="#a9b8d6", Repressed_Promoter="#8e8e9e",
                Polycomb="#74538b", Active_Enhancer="#b9622a", Poised_Enhancer="#e4a96b",
                CTCF_Site="#45877f", Other="#cfcfcf")
directions <- c(lost="#193c4d",below_cutoff="#c9c9c9",gained="#b9622a")
arms <- fread(file.path(out,"panelC.tsv"))[rule %in% names(selections)]
fates <- fread(file.path(out,"panelF.tsv"))[rule %in% names(selections)]

# 30i2.1  Each loop contributes both arms to its direction group in 2C
# The n on the axis counts loops. The percentages count two arms per loop,
# including both occurrences of a coordinate shared by two different loops.
arms[,class_index := match(class,names(categories))]
arms[,row := match(direction,c("invariant","down","up"))]
stopifnot(!anyNA(arms$class_index), !anyNA(arms$row),
          all(arms[,sum(arm_count) == 2 * unique(loops),by=.(rule,direction)]$V1))
setorder(arms,rule,row,class_index)
arms[,percent := 100*arm_count/(2*loops)]
arms[,right := cumsum(percent),by=.(rule,direction)]
arms[,left := right-percent]
arms[,text := fifelse(percent>=6,sprintf("%.0f",percent),"")]
arms[,fill := categories[class_index]]
print(arms[direction=="up" & class=="Bivalent_Promoter",.(rule,loops,arm_count,percent,text)])
write_precise(arms,file.path(out,"arm_bars.tsv"))

# 30i2.2  Within each class in 2F count a loop once
# The CTCF row can reuse a loop in a different row. Summing class counts
# would give a misleading denominator. The middle sector here is the
# nonsignificant portion, previously called invariant.
fates[,column := seq_len(.N),by=rule]
bars <- melt(fates,id.vars=c("rule","class","column","loops"),
             measure.vars=names(directions),variable.name="direction",value.name="n",
             variable.factor=FALSE)
bars[,order_index := match(direction,names(directions))]
setorder(bars,rule,column,order_index)
stopifnot(all(bars[,sum(n) == unique(loops),by=.(rule,class)]$V1))
bars[,percent := 100*n/loops]
bars[,top := cumsum(percent),by=.(rule,column)]
bars[,bottom := top-percent]
bars[,text := fifelse(percent>=4,sprintf("%.0f%%",percent),"")]
bars[,fill := directions[order_index]]
print(bars[column==4L & direction=="gained",.(rule,class,n,loops,percent)])
write_precise(bars,file.path(out,"fate_bars.tsv"))

# 30i2.3  Keep the original annotation cutoffs of 6% and 4%
# A missing number inside a sector can represent a small nonzero group.
# Compare the two staged panels with the finest positions after correcting
# BED starts. The original notebook text about dropping bivalent promoters
# conflicts with both the table and the plotted sector.
arms[,version := factor(rule,names(selections),selections)]
bars[,version := factor(rule,names(selections),selections)]
parts <- unique(arms[,.(version,row,direction,loops)])
parts[,label := sprintf("%s   n = %s",c("NS","Lost","Gained")[row],format(loops,big.mark=",",trim=TRUE))]
arm_plot <- ggplot(arms) +
    geom_rect(aes(xmin=left,xmax=right,ymin=row-.31,ymax=row+.31,fill=class),
              colour="white",linewidth=.22) +
    geom_text(aes(x=(left+right)/2,y=row,label=text,colour=class_index %in% c(2,3,6,8)),
              size=3,fontface="bold") +
    scale_colour_manual(values=c("FALSE"="white","TRUE"="#1b1b1b"),guide="none") +
    geom_text(data=parts,aes(x=-2,y=row,label=label),size=3.1,hjust=1) +
    scale_fill_manual(values=categories,breaks=names(categories),labels=gsub("_"," ",names(categories))) +
    scale_x_continuous(breaks=seq(0,100,25),limits=c(-40,100),expand=c(0,0)) +
    scale_y_continuous(breaks=NULL,expand=expansion(add=.17)) +
    facet_grid(rows=vars(version),switch="y") +
    guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
    labs(title="2C   Which marks does each loop end carry?",x="Arm occurrences (%)",y=NULL,fill=NULL) +
    theme_minimal(base_size=11) +
    theme(legend.position="bottom",strip.text.y.left=element_text(angle=0,hjust=1),
          legend.text=element_text(size=9),panel.grid=element_blank())

fate_plot <- ggplot(bars) +
    geom_rect(aes(xmin=column-.35,xmax=column+.35,ymin=bottom,ymax=top,fill=direction),
              colour="white",linewidth=.26) +
    geom_text(aes(x=column,y=(bottom+top)/2,label=text,colour=direction=="below_cutoff"),size=2.9) +
    geom_text(data=bars[order_index==1L],aes(x=column,y=104,label=paste0("n=",loops)),size=2.8) +
    scale_fill_manual(values=directions,breaks=names(directions),labels=c("Lost","NS","Gained")) +
    scale_colour_manual(values=c("FALSE"="white","TRUE"="#242424"),guide="none") +
    scale_x_continuous(breaks=1:5,labels=c("Enhancer\npair","Promoter +\nenhancer",
                           "Promoter\npair","Polycomb\npair","Two CTCF\nhits")) +
    scale_y_continuous(limits=c(0,108),breaks=seq(0,100,25),expand=c(0,0)) +
    facet_wrap(vars(version),nrow=1) +
    labs(title="2F   How often do contacts change within each paired class?",
         x=NULL,y="Loops in class (%)",fill=NULL,
         caption="NS indicates an adjusted P of at least 0.05. CTCF can overlap another class.") +
    theme_minimal(base_size=11) +
    theme(legend.position="bottom",panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          axis.text.x=element_text(size=8),strip.text=element_text(face="bold"))
page <- (arm_plot / fate_plot) + plot_layout(heights=c(1,1.05))
ggsave(figure,page,width=12.9,height=9.1,device=grDevices::cairo_pdf)
cat("Saved",figure,"and both bar tables in",out,"\n")
