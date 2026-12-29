# 29_ub_dependence/section_29x11_figure.R
# How large is the adult difference and how does it depend on which assay defines the sites?
# Unit    a held pair or partition, paired age effect or difference of genotype contrasts
# Inputs  29x10 plotting tables
# Outputs 29_ub_dependence/figures/ flat.pdf, flat.png and the superseded label set
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x11_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source_dir <- "29_ub_dependence/tables"
out <- "29_ub_dependence/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_plot <- function(name) fread(file.path(source_dir,paste0("flat_figure_",name,".tsv")),dec=".")
exposures <- read_plot("exposure_points")
pairs <- read_plot("age_pairs")[contrast!="interaction"]
intervals <- read_plot("intervals")[contrast!="interaction"]
tests <- read_plot("checks")
ink <- "#182D42"
quiet <- "#465A6D"
blue <- "#08677B"
purple <- "#923660"
gold <- "#AC5210"
colors <- c(lower_ub=blue,higher_ub=purple)
ticks <- c(0,1,2.6,3.6)
style <- theme_minimal(base_family="DejaVu Sans",base_size=11)+
    theme(text=element_text(colour=ink),plot.title.position="plot",plot.title=element_text(size=13.2,face="bold"),
       plot.subtitle=element_text(size=10.4,colour=quiet,margin=margin(b=10)),axis.text=element_text(colour=ink),
       axis.title=element_text(size=10.5),legend.position="bottom",legend.title=element_blank(),
       panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
       panel.grid.major.y=element_line(colour="#E2E9F0",linewidth=.32),
       legend.margin=margin(0,0,0,0),plot.margin=margin(9,14,9,14))
references <- list(geom_hline(yintercept=0,colour=quiet,linewidth=.35),
                    geom_vline(xintercept=1.8,colour="#DFE6EB",linewidth=.55))

# 29x11.1  Separate independent validation points from choosing and held means ----
exposure_plot <- function(name,title,subtitle) {
  d <- exposures[assay==name]
  d[,contrast:=ifelse(at<1.8,"lower_ub","higher_ub")]
  means <- unique(d[,.(contrast,at,chosen,held)])
  bounds <- range(c(0,d$y,d$chosen,d$held))
  limits <- bounds+diff(bounds)*c(-.08,.09)
  ggplot(d,aes(x,y,colour=contrast))+references+
     geom_point(size=if (name=="H2AK119ub") 2.2 else 1.5,alpha=.45,show.legend=FALSE)+
     geom_point(data=means,aes(x=at-.25,y=chosen,shape="Selection mean"),size=3.2,stroke=1,colour=ink)+
     geom_point(data=means,aes(x=at+.25,y=held,shape="Held mean"),size=3.3)+
     scale_shape_manual(values=c("Selection mean"=4,"Held mean"=16),breaks=c("Selection mean","Held mean"))+
     scale_colour_manual(values=colors,guide="none")+
     scale_x_continuous(limits=c(-.55,4.15),breaks=ticks,labels=rep(c("Lower K36","Upper K36"),2L))+
     scale_y_continuous(limits=limits)+
     labs(title=title,subtitle=subtitle,x="Small H2AK119ub change                         H2AK119ub gain",
          y=paste0(name," change in log2(1 + signal)"))+style
}

# 29x11.2  Join the two ub comparisons within an age and numbered pair ----
pairs[,x:=2.6*(age=="adult")+(contrast=="higher_ub")+seq(-.145,.145,length.out=4L)[rep]]
intervals[,x:=2.6*(age=="adult")+(contrast=="higher_ub")+.32]
c_panel <- ggplot(pairs,aes(x,value))+references+
   geom_line(aes(group=interaction(age,rep)),colour="#98AAB7",linewidth=.38)+
   geom_point(aes(fill=contrast),shape=21,stroke=.4,size=2.6,colour="white")+
   geom_errorbar(data=intervals,aes(x=x,ymin=low,ymax=high,colour=contrast),inherit.aes=FALSE,
                 width=.10,linewidth=.6)+
   geom_point(data=intervals,aes(x=x,y=estimate,colour=contrast),inherit.aes=FALSE,size=2.8,shape=15)+
   scale_colour_manual(values=colors,guide="none")+scale_fill_manual(values=colors,guide="none")+
   scale_x_continuous(limits=c(-.48,4.20),breaks=ticks,labels=rep(c("Small","Gain"),2L))+
   labs(title="C   H3K27me3 separation by H3K36me2 change",
        subtitle="Four numbered pairs per age. Squares show the mean and 95% t interval.",
        x="P12                                               Adult",
        y="H3K27me3 genotype effect on\nlog2(upper / lower K36 group)")+style

# 29x11.3  Contrast intervals from different sources of variation ----
tests[,row:=.N-.I]
estimates <- rbind(tests[,.(row=row+.13,estimate,low,high,source="Libraries")],
              tests[,.(row=row-.13,estimate,low=chromosome_low,high=chromosome_high,source="Chromosomes")])
for (earlier in c(FALSE,TRUE)) {
  a <- exposure_plot("H2AK119ub","A   H2AK119ub in separate library sets",
          "Six held library pairs, averaged over each pair’s four validation sets.")
  b <- exposure_plot("H3K36me2","B   H3K36me2 response in the same site groups",
        if (earlier) "One point per partition of the same six pairs across two roles and baseline."
        else "36 partitions of the same six pairs into selection, baseline and validation.")
  d_panel <- ggplot(estimates,aes(estimate,row,colour=source,shape=source))+
     geom_vline(xintercept=0,colour=quiet,linewidth=.4)+geom_segment(aes(x=low,xend=high,yend=row),linewidth=.7)+
     geom_point(size=2.4)+scale_colour_manual(values=c(Libraries=blue,Chromosomes=gold))+
     scale_shape_manual(values=c(Chromosomes=15,Libraries=16))+
     scale_y_continuous(limits=c(-.55,5.55),breaks=tests$row,
          labels=paste(tests$description,sprintf("%+.2f",tests$estimate)))+
     labs(title="D   Difference in adult H3K27me3 separation",
       subtitle=if (earlier) "Each line shows a 95% interval for the same estimate."
                else "95% intervals use libraries and chromosomes separately.",
       y=NULL,x="Gain minus comparison group (log2 units)")+style+
     theme(panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour="#E2E9F0",linewidth=.35))
  note <- if (earlier) "Small and gain groups use H2AK119ub change in one half of the assays." else
        "Small changes are within ±0.05 and gains are ≥0.20 in the change of log2(1 + H2AK119ub signal)."
  chart <- (a+b)/(c_panel+d_panel)+plot_annotation(
      title="H3K27me3 responses at small and large H2AK119ub changes",
      subtitle="18,384 active H3K27ac summit candidates. Mutant minus control in cerebellum, measured in 4,001 bp windows.",
      caption=paste0(note," Upper and lower refer to H3K36me2 change quarters.\n",
        "The last row compares called H2AK119ub gains to sites without a call. Chromosome intervals hold libraries and weights fixed."),
      theme=theme(text=element_text(family="DejaVu Sans"),plot.title=element_text(colour=ink,face="bold",size=18),
        plot.subtitle=element_text(colour=quiet,size=12),plot.caption=element_text(hjust=0,colour=quiet,size=10),
        plot.margin=margin(15,18,14,18)))
  filename <- if (earlier) "flat_earlier.pdf" else "flat.pdf"
  ggsave(file.path(out,filename),chart,width=15.5,height=10.2,device=cairo_pdf,bg="white")
  if (!earlier) ggsave(file.path(out,"flat.png"),chart,width=15.5,height=10.2,dpi=150,bg="white")
}
cat("Saved original and revised label variants in",out,"\n")
