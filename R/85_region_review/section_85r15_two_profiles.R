# 85_region_review/section_85r15_two_profiles.R
# Does sorting regions by CAC give the same response profile as sorting by PC1?
# Unit: 25 kb bin percentile group and the two female batch differences.
# Inputs: 85r14 figure.tsv and profile_limits.tsv. No raw data needed.
# Outputs: 85_region_review/figures/{profiles.pdf,profiles.svg,profiles.png,
#          plot_points.tsv,design.pdf,pre_units.pdf}
# Working directory: research/R
# Rscript 85_region_review/section_85r15_two_profiles.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
root <- "85_region_review"
folder <- file.path(root,"figures")
dir.create(folder,showWarnings=FALSE)
values <- read.delim(file.path(root,"tables/figure.tsv"))
bounds <- read.delim(file.path(root,"tables/profile_limits.tsv"))
navy <- "#102F47"
muted <- "#435C72"
colour <- c(F_T="#155C95",F_share="#903F73")
unit <- c(F_T="Total modified CG",F_share="5hmCG share")
cohort <- format(sum(values$bins[values$exposure=="emseq_CAC" & values$response=="F_T"]),big.mark=",")

# 1. Use actual percentile midpoints. The end groups span 1 and 4
# percentiles separately. Offset the two female points horizontally
# by 0.45 percentile while keeping the mean at the true midpoint.
points <- bind_rows(lapply(c("F1","F2"),function(batch) {
  dx <- if (batch=="F1") -.45 else .45
  data.frame(values[c("exposure","response","percentile_mid")],batch,
             x=values$percentile_mid+dx,y=values[[batch]])
}))
print(head(points))
write_precise(points,file.path(folder,"plot_points.tsv"))

# 2. Give both columns the same vertical range for each response.
# The genotype differences on the vertical axes are in percentage
# points. The two ordering variables use different native units.
show_change <- function(measure,target,heading=NULL) {
  g <- values[values$exposure==measure & values$response==target, ]
  p <- points[points$exposure==measure & points$response==target, ]
  limits <- bounds[bounds$response==target,c("bottom","top")]
  text <- sprintf("Pearson r = %.3f       Spearman ρ = %.3f",g$pearson_r[1],g$spearman_rho[1])
  ink <- colour[target]
  ruler <- if (target=="F_T") c(-2,0,2,4) else c(-4,-2,0,2)
  lower <- if (measure=="emseq_CAC") "Percentile of change in CAC protection" else "Percentile of change in PC1"
  plot <- ggplot(g,aes(percentile_mid,effect))+
      geom_hline(yintercept=0,colour="#90A4B6",linewidth=.45)+
      geom_errorbar(aes(ymin=low,ymax=high),colour=ink,linewidth=.42,width=1.05)+
      geom_line(aes(linetype="Mean change"),colour=ink,linewidth=.78)+
      geom_point(data=p,aes(x,y,shape=batch,fill=batch,colour=batch),
                 size=1.8,stroke=.42,inherit.aes=FALSE)+
      annotate("label",x=.4,y=limits$top-.08*(limits$top-limits$bottom),hjust=0,
               label=text,label.padding=grid::unit(.08,"lines"),colour=muted,size=3.35,linewidth=0)+
      scale_x_continuous(breaks=seq(0,100,20))+
      scale_y_continuous(breaks=ruler)+
      coord_cartesian(xlim=c(-2,102),ylim=unlist(limits),expand=FALSE)+
      scale_shape_manual(values=c(F1=21,F2=22),labels=c("Female batch 1","Female batch 2"),
          name=NULL,guide=guide_legend(order=1,override.aes=list(size=2.5,colour=navy,fill=c(navy,"white"))))+
      scale_colour_manual(values=c(F1="white",F2=unname(ink)),guide="none")+
      scale_fill_manual(values=c(F1=unname(ink),F2="white"),guide="none")+
      scale_linetype_manual(values=c("Mean change"=1),name=NULL,
          guide=guide_legend(order=2,override.aes=list(colour=navy)))+
      labs(title=heading,x=if (target=="F_share") lower else NULL,
           y=if (measure=="emseq_CAC") paste0(unit[target],"\nchange (points)") else NULL)+
      theme_minimal(base_size=10.5)+theme(
        plot.title=element_text(size=11.8,face="bold",colour=navy,margin=margin(b=12)),
        panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
        panel.grid.major.y=element_line(linewidth=.34,colour="#D8E2EB"),
        axis.line.x=element_line(colour="#B5C9D7",linewidth=.34),
        axis.text=element_text(colour=muted,size=10),axis.title.x=element_text(colour=muted,size=10.8),
        axis.title.y=element_text(colour=ink,face="bold",size=10.8,margin=margin(r=10)),
        plot.margin=margin(5,12,5,10),legend.text=element_text(colour=navy))
  if (target=="F_T") plot <- plot+theme(axis.text.x=element_blank())
  if (measure=="P13_change") plot <- plot+theme(axis.text.y=element_blank())
  plot
}
A <- show_change("emseq_CAC","F_T","Adult male pilot EM-seq change in protected CAC")
B <- show_change("P13_change","F_T","P13 Hi-C change in compartment score (PC1)")
C <- show_change("emseq_CAC","F_share")
D <- show_change("P13_change","F_share")

# 3. Preserve both earlier figure texts. In the intermediate version
# the wording implied a percentage-point unit for PC1 as well. The
# final wording limits those units to the DNA vertical axes.
for (version in c("design","pre_units","profiles")) {
  title <- "Total modified CG tracks CAC changes. Its 5hmCG share tracks PC1."
  tissue <- "Adult female cerebellar DNA responses"
  note <- "All changes are Bap1 mutant minus control. CG changes use percentage points. Bars show 95% chromosome jackknife intervals."
  left <- A
  if (version=="design") {
    title <- "Two regional predictors distinguish the amount and form of modified CG"
    tissue <- "Adult female DNA responses"
    note <- "All changes are mutant minus control. Markers show the two female batches separately. Bars show 95% chromosome jackknife intervals."
    left <- A+labs(title="Male pilot EM-seq change in protected CAC")
  }
  if (version=="pre_units")
    note <- "Changes are Bap1 mutant minus control in percentage points. Markers show each female batch. Bars show 95% chromosome jackknife intervals."
  caption <- paste("Each female batch has one pool per genotype. The pilot has two males per genotype. P13 Hi-C has three libraries per genotype.",
          "Groups span 5 percentiles, splitting each end into 1% and 4%. Correlations use individual genomic bins. Share = 5hmCG / (5mCG + 5hmCG).",sep="\n")
  if (version=="design") caption <- paste("Each female batch has one pool per genotype. The pilot has two males and P13 Hi-C has three libraries per genotype.",
          "Groups span 5 percentiles with the outermost 1% shown separately. Correlations use individual genomic bins. Share = 5hmCG / (5mCG + 5hmCG).",sep="\n")
  subtitle <- sprintf("%s across %s autosomal 25 kb bins, ordered separately by each measurement.\n%s",tissue,cohort,note)
  fig <- (left+B+C+D+plot_layout(ncol=2,guides="collect")+
    plot_annotation(title=title,subtitle=subtitle,caption=caption,
       theme=theme(plot.title=element_text(face="bold",colour=navy,size=17),
          plot.subtitle=element_text(colour=muted,size=10.9,lineheight=1.35,margin=margin(t=5,b=18)),
          plot.caption=element_text(hjust=0,colour=muted,size=9.7,lineheight=1.25),
          plot.margin=margin(16,19,14,19)))) &
    theme(legend.position="bottom",legend.justification="left",legend.box="horizontal",legend.margin=margin(1,8,0,2))
  ggsave(file.path(folder,paste0(version,".pdf")),fig,width=12.8,height=8,device=cairo_pdf)
  if (version=="profiles") {
    ggsave(file.path(folder,"profiles.svg"),fig,width=12.8,height=8,device=grDevices::svg)
    ggsave(file.path(folder,"profiles.png"),fig,width=12.8,height=8,dpi=180)
  }
  cat(version,nrow(points),"batch points in",folder,"\n")
}
