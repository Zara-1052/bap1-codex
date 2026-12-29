# 56_strand_audit/section_56sa14_read_the_review.R
# How much weight can each pair of pilot animals carry?
# Unit: a paired change in the DNMT3A slope and its genomic interval.
# Inputs: 56sa02 counts, 56sa05 effects, 56sa06 contrasts, 56sa09 support, 56sa12 sensitivity.
# Outputs: tables/pilot_summary.tsv, historical/chromosome_maxima.tsv and figures/paired_slopes.pdf.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa14_read_the_review.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2)})
source("56_strand_audit/audit_inputs.R")
folder <- "56_strand_audit/figures"
dir.create(folder,showWarnings=FALSE)
data <- function(name) read.delim(file.path(strand_tables,paste0(name,".tsv")),check.names=FALSE)
counts <- data("counts")
effects <- data("effects")
contrasts <- data("contrasts")
support <- data("support")
adjusted <- data("context")

# 1. Total coverage is additive. Maximum depth is not. Preserve
# the historical sum and the real maximum for all four animals.
maxima <- counts %>% group_by(sample) %>% summarise(summed_maxima=sum(max_depth),
    largest_depth=max(max_depth),chrom=chrom[which.max(max_depth)],.groups="drop")
print(maxima)
write_precise(maxima,file.path(strand_history,"chromosome_maxima.tsv"))
print(filter(support,group=="gain"))
stopifnot(all(counts$covered==counts$plus+counts$minus),
          all(counts$both<=pmin(counts$plus,counts$minus)))

# 2. Show the same strand exposure in two disjoint designs. The
# estimate is a paired coefficient change. The intervals hold mice
# fixed, with a common chromosome removed from all relevant terms.
primary <- effects %>% filter(group=="gain",model=="joint",score=="A",
           measurement %in% c("both","single")) %>%
     transmute(pair=as.character(pair),measure=measurement,first,second,estimate,se,lo,hi)
paired <- contrasts %>% filter(contrast=="mean",model=="joint",score=="A",
          measurement %in% c("both","single")) %>%
     transmute(pair="mean",measure=measurement,estimate,se,lo,hi)
totals <- bind_rows(primary,paired)
print(totals)
write_precise(totals,file.path(strand_tables,"pilot_summary.tsv"))

# 3. Overlay the post hoc adjustment using the coverage profile
# learned on chromosomes outside the test set. It can remove real
# sequence dependence as well as bias, especially in pair two.
bias <- adjusted %>% filter(metric=="pooled_bias") %>%
       select(pair,measure,estimate,se,lo,hi)
points <- bind_rows(mutate(totals,model="Joint scores"),mutate(bias,model="With coverage profile")) %>%
   mutate(model=factor(model,levels=c("Joint scores","With coverage profile")),
       y=4-match(pair,c("1","2","mean"))+ifelse(model=="Joint scores",.14,-.14),
       comparison=ifelse(measure=="both","Both strands within each mouse","Disjoint single-strand sites"),
       printed=sprintf("%+.2f",estimate))
write_precise(points,file.path(folder,"paired_slopes.tsv"))
ink <- "#18354C"
thin <- with(support,pct[group=="gain" & pair==2 & sample=="m"])
stopifnot(length(thin)==1L)
figure <- ggplot(points,aes(estimate,y,colour=model))+
   facet_wrap(~comparison,nrow=1)+
   geom_vline(xintercept=0,colour="#7991A3",linewidth=.45)+
   geom_hline(yintercept=c(1.5,2.5),colour="#D7E1E6",linewidth=.35)+
   geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=.13,linewidth=.64)+
   geom_point(aes(shape=model),size=2.9)+
   geom_text(aes(x=hi+.17,label=printed),hjust=0,size=3.65,fontface="bold",show.legend=FALSE)+
   scale_shape_manual(NULL,values=c(16,17))+
   scale_colour_manual(NULL,values=c("#175B85","#A44D2A"))+
   scale_y_continuous(breaks=1:3,labels=c("Equal pair mean","3200 and 3201","3139 and 3391"))+
   scale_x_continuous(breaks=seq(-8,6,2))+
   coord_cartesian(ylim=c(.55,3.45),xlim=c(min(-6.8,min(points$lo)-.5),max(4,max(points$hi)+1.7)),expand=FALSE)+
   labs(x="Change in DNMT3A slope (percentage points per SD of strand score difference)",y=NULL,
      title="The pilot estimates depend on which strand observations are available",
      subtitle="Normal gain windows     •     Mutant minus control in each male pair     •     Both P12 screens contribute",
      caption=paste("The 95% intervals omit whole autosomes and hold the four mice fixed. The adjusted comparison uses stable-window coverage from other chromosomes.",
          sprintf("Both-strand coverage in 3201 represents %.2f%% of the selected CpGs by screen weight. The two designs share animals and genomic neighborhoods.",thin),sep="\n"))+
   theme_minimal(base_size=11.5)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
     panel.grid.major.x=element_line(colour="#E2EAF0",linewidth=.3),panel.spacing=grid::unit(1.4,"lines"),
     strip.text=element_text(size=12,colour=ink,face="bold"),legend.position="top",
     axis.title.x=element_text(colour=ink,margin=margin(t=12)),axis.text=element_text(colour=ink),
     plot.title=element_text(size=16,colour=ink,face="bold"),plot.subtitle=element_text(colour="#526678"),
     plot.caption=element_text(size=9.8,hjust=0,colour="#526678",lineheight=1.2,margin=margin(t=13)),
     plot.title.position="plot",plot.caption.position="plot",plot.margin=margin(16,22,15,15))
ggsave(file.path(folder,"paired_slopes.pdf"),figure,width=13,height=6.25,device=cairo_pdf)
cat("Saved the twelve plotted comparisons to",folder,"\n")
