# 65_histones/06_development/section_65z5_fixed_figure.R
# Which developmental contrasts persist at the summit or after matching?
# Unit    A regional odds ratio or a difference in adult library profiles.
# Inputs  65y5 prevalence and 65z2 weighted sample means.
# Outputs 65_histones/06_development/figures/{figure_odds,figure_samples}.tsv
#         and fixed_regions.{pdf,png,svg}.
# From research/R in cleave run
# Rscript 65_histones/06_development/section_65z5_fixed_figure.R

source("65_histones/contrast_display.R")
root <- "65_histones/06_development"
out <- file.path(root,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rates <- read.delim(file.path(root,"tables/enrichment.tsv"))
profiles <- read.delim(file.path(root,"tables/samples.tsv"))

# 1. Select the six same-direction comparisons. Every row carries
# both side-specific denominators. Context here describes the full peak.
primary <- subset(rates,norm=="none" & group==response)
subgroup <- function(sign,shape,condition) {
  row <- primary[primary$region==shape & primary$group==sign & primary$scope==condition,]
  stopifnot(nrow(row)==1L)
  row
}
odds <- rbind(subgroup("up","full","all"),subgroup("up","summit","all"),
    subgroup("up","full","ac_only"),subgroup("dn","full","all"),
    subgroup("dn","summit","all"),subgroup("dn","full","me3_only"))
write_precise(odds,file.path(out,"figure_odds.tsv"))
shown <- data.frame(label=c("Gain   ·   full peak","Gain   ·   summit","Gain   ·   full peak, H3K27ac only",
       "Loss   ·   full peak","Loss   ·   summit","Loss   ·   full peak, H3K27me3 only"),
       group=as.integer(odds$group=="dn"),a=odds$hits,b=odds$n,c=odds$ref_hits,d=odds$ref_n,
       estimate=odds$log2OR,low=odds$lo,high=odds$hi)
forest <- show_comparison(shown,"A    Does an adult mutant change follow the direction of normal development?",
         c("Normal change and region","Same direction","Other regions","log₂ odds ratio","Estimate"),
         c(-.7,1.55),c(-.5,0,.5,1,1.5))

# 2. For each library, subtract the mean signal among comparison
# peaks. Then take mutant minus control within the paired collection.
# A vertical bar marks the mean over six pairs, equally weighted.
focus <- subset(profiles,scope=="all" & series=="lab_six" & metric=="mean_logCPM" & region=="full")
pair_data <- function(group,method) {
  x <- focus[focus$contrast==group & focus$standardize==method,]
  select <- function(condition) x[x$condition==condition,c("pair","date","difference")]
  d <- merge(select("control"),select("mutant"),by=c("pair","date"),all=TRUE)
  names(d)[3:4] <- c("control","mutant")
  stopifnot(nrow(d)==6L,!anyNA(d),!anyDuplicated(d$pair))
  data.frame(d,group,standardize=method,effect=d$mutant-d$control)
}
pairs <- rbind(pair_data("up","none"),pair_data("up","joint"),pair_data("dn","none"),pair_data("dn","joint"))
write_precise(pairs,file.path(out,"figure_samples.tsv"))
pairs$y <- rep(4:1,each=6L)
pairs$height <- pairs$y+rep(seq(-.14,.14,length.out=6L),4L)
pairs$color <- as.integer(pairs$group=="dn")
lines <- aggregate(effect~y+color,pairs,mean)
lines$label <- c("Gain   ·   all","Gain   ·   matched","Loss   ·   all","Loss   ·   matched")[5L-lines$y]
print(lines)
dots <- ggplot(pairs,aes(colour=factor(color)))+
  geom_vline(xintercept=0,colour="#87969B",linewidth=.45)+
  geom_text(data=lines,aes(y=y,label=label),x=-.76,hjust=0,size=3.8)+
  geom_text(data=lines,aes(y=y,label=sprintf("Mean  %+.3f",effect)),x=-.465,size=3.5,fontface="bold")+
  geom_point(aes(x=effect,y=height),shape=21,fill="white",size=2.7,stroke=.9)+
  geom_segment(data=lines,aes(x=effect,xend=effect,y=y-.31,yend=y+.31),linewidth=1)+
  scale_colour_manual(values=colors,guide="none")+
  scale_y_continuous(limits=c(.45,4.5),expand=c(0,0))+
  scale_x_continuous(limits=c(-.77,.37),expand=c(0,0),breaks=(-3:3)/10,labels=function(x) sprintf("%.1f",x))+
  labs(title="B    What happens to adult signal when the comparison peaks are matched?",
       subtitle="Each point compares one mutant with an age-, sex- and collection-matched control. Bars show the mean.",
       x="Difference in mean log₂(CPM + 0.25)",y=NULL)+
  theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text.y=element_blank(),
      plot.title=element_text(face="bold",size=12.5,colour=ink),axis.title.x=element_text(hjust=.82),
      plot.margin=margin(5,8,5,6))
figure <- (forest/dots)+plot_layout(heights=c(8,6))+plot_annotation(
    title="Adult H2AK119ub losses recur at full developmental peaks",
    subtitle="The excess weakens at 401 bp summits and within peaks marked only by H3K27me3 in adult controls.",
    caption=paste0("A uses collection-adjusted edgeR, FDR < 0.05, scaled by high-quality autosomal depth. Bars show the middle 95% of 10,000 chromosome draws.\n",
       "B balances width, normal late H2AK119ub density and adult control H3K27ac and H3K27me3 overlap. Support changes with matching."),
    theme=headings)
for (ext in c("pdf","png","svg")) {
  device <- switch(ext,pdf=grDevices::cairo_pdf,png="png",svg=grDevices::svg)
  ggsave(file.path(out,paste0("fixed_regions.",ext)),figure,width=12.2,height=8.1,
         device=device,dpi=200,bg="white")
}
cat("Saved six intervals and",nrow(pairs),"paired contrasts in",out,"\n")
