# 29_takei/section_29t21_spatial_figures.R
# Does a positive spatial contrast recur across normal mice and assay scales?
# Unit    A representative 4,001 bp site or a 200 kb image region.
# Inputs  29t16 prediction increments, 29t19 paired image assignments,
#         29t20b full-depth and matched-depth prediction comparisons.
# Outputs 29_takei/figures/ normal_assignments.pdf, prediction.pdf and
#         the measurement tables behind all four panels.
# From research/R in cleave run
# Rscript 29_takei/section_29t21_spatial_figures.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
folder <- "29_takei/tables/transfer"
out <- "29_takei/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
weights <- fread(file.path(folder,"takei_paircheck_effects.tsv"))
predictions <- fread(file.path(folder,"takei_median_models.tsv.gz"))
sampled <- fread(file.path(folder,"takei_depth_summary.tsv"))
labels <- c(intensity="H3K27me2 median",frequency="H3K27me2 fraction",
            without_K27me3="H3K27me2-only fraction",both_marks="Dual-positive fraction",
            cell_weighted="H3K27me2 only, equal cells")
colors <- c("#16637B","#B34A1F","#3F3E64")

# 29t21.1  Separate mouse assignment, averaged weights and paired difference ----
# The channel threshold is strictly above 1.5 standardized units.
# The same mutant and control sequencing libraries contribute to all
# estimates. A second image mouse gives an alternative assignment.
q <- weights[source=="assigned" & scale=="ratio"]
q[,marker:=factor(labels[selection],levels=rev(labels))]
main <- q[rule!="two_minus_one"]
main[,cohort:=factor(rule,levels=c("one","two","average"),
                      labels=c("Mouse 1","Mouse 2","Averaged weights"))]
changes <- q[rule=="two_minus_one"]
write_precise(main,file.path(out,"assigned_responses.tsv"))
write_precise(changes,file.path(out,"assignment_differences.tsv"))

style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
    panel.grid.major.y=element_blank(),legend.position="bottom",legend.title=element_blank(),
    axis.title.y=element_blank(),axis.text=element_text(color="#1E3242"),
    panel.spacing=grid::unit(1.6,"lines"),plot.title.position="plot",
    plot.title=element_text(face="bold",size=13),plot.subtitle=element_text(color="#435360",size=10),
    plot.margin=margin(10,16,8,10))
heading <- theme(plot.title=element_text(face="bold",size=17),plot.subtitle=element_text(size=11),
                 plot.margin=margin(12,16,6,16))
shift <- position_dodge(width=.63)
a <- ggplot(main,aes(adult,marker,color=cohort))+
  geom_vline(xintercept=0,linetype=2,color="grey55")+
  geom_errorbar(aes(xmin=adult_low,xmax=adult_high),position=shift,width=.12,linewidth=.7)+
  geom_point(position=shift,size=2.4)+scale_color_manual(values=colors)+
  labs(title="A   Which mouse defines high and low regions?",
    subtitle="The groups are selected within normal H3K27me3 deciles. Bars show 95% intervals across laboratory pairs.",
    x="Adult mutant minus control change in log₂(upper / lower mean H3K27me3)")+style
# A paired difference must be formed within each sample or draw
# before calculating either interval. These limits come from 29t19.
intervals <- rbind(changes[,.(marker,adult,unit="Laboratory pairs",low=adult_low,high=adult_high)],
    changes[,.(marker,adult,unit="Chromosomes",low=adult_chr_low,high=adult_chr_high)])
intervals[,unit:=factor(unit,levels=c("Laboratory pairs","Chromosomes"))]
b <- ggplot(intervals,aes(adult,marker,color=unit))+
  geom_vline(xintercept=0,linetype=2,color="grey55")+
  geom_errorbar(aes(xmin=low,xmax=high),position=shift,width=.12,linewidth=.7)+
  geom_point(position=shift,size=2.4)+scale_color_manual(values=colors[c(3,2)])+
  labs(title="B   Does the assignment change the result?",
       subtitle="A positive difference means a larger estimated change when mouse 2 defines the groups.",
       x="Mouse 2 assignment minus mouse 1 assignment (log₂ units)")+style
first <- (a/b)+plot_annotation(title="Normal H3K27me2 and the local H3K27me3 response",
    subtitle="One H2AK119ub gain per region. Fractions use a cutoff above 1.5 for H3K27me2 and H3K27me3.",
    theme=heading)
ggsave(file.path(out,"normal_assignments.pdf"),first,device=cairo_pdf,width=10.5,height=8.5)

# 29t21.2  Compare regions to summits, then match cell and spot counts ----
# The first panel asks what granule measurements add to each
# baseline. The second compares that gain with a different cell type.
model_labels <- c(minimal="Sequence and coverage",context="+ Laboratory controls",
              normal="+ Developmental ChIP",joint="+ Other genotype responses")
targets <- c(k36me2_d="Adult H3K36me2",me3_d="Adult H3K27me3")
extra <- predictions[target=="me3_d" & first=="Granule_all" & second=="baseline" &
                     population %in% c("regional","single")]
extra[,population_label:=factor(population,levels=c("regional","single"),
                           labels=c("200 kb region","Single 4,001 bp site"))]
extra[,model:=factor(model_labels[adjust],levels=rev(model_labels))]
depth <- sampled[adjust=="context" & target %in% names(targets)]
depth[,panel:=paste(targets[target],"vs",other)]
depth[,panel:=factor(panel,levels=rev(unlist(lapply(targets,function(tag)
                             paste(tag,"vs",c("Bergmann","Purkinje"))))))]
stopifnot(nrow(extra)==8L,nrow(depth)==4L,!anyNA(extra$model),!anyNA(depth$panel))
write_precise(extra,file.path(out,"regional_increment.tsv"))
write_precise(depth,file.path(out,"matched_advantage.tsv"))
increment <- ggplot(extra,aes(delta,model,color=population_label))+
  geom_vline(xintercept=0,linetype=2,color="grey55")+
  geom_errorbar(aes(xmin=low,xmax=high),width=.13,position=shift,linewidth=.75)+
  geom_point(position=shift,size=2.5)+scale_color_manual(values=colors[1:2])+
  labs(title="A   Larger H3K27me3 prediction gains across 200 kb regions",
       subtitle="Each baseline adds the indicated terms to the previous model. Bars show 95% chromosome intervals.",
       x="Gain in Q² after adding the nine granule image medians")+style
d <- ggplot(depth,aes(y=panel))+
  geom_vline(xintercept=0,linetype=2,color="grey55")+
  geom_segment(aes(x=full,xend=balanced,yend=panel),color="#A6ACB7",linewidth=.65)+
  geom_errorbar(aes(x=balanced,xmin=low,xmax=high),color=colors[1L],width=.15,linewidth=.8)+
  geom_point(aes(x=full,color="Full profile"),shape=1,size=3,stroke=1.1)+
  geom_point(aes(x=balanced,color="Matched profile"),size=2.7)+
  scale_color_manual(values=c("Full profile"=colors[3L],"Matched profile"=colors[1L]))+
  labs(title="B   Matching cell and spot counts reduces the granule advantage",
       subtitle="Regional threshold fractions with laboratory controls. Bars show 95% chromosome intervals at matched depth.",
       x="Granule Q² gain minus the alternative cell type’s gain")+style
second <- (increment/d)+plot_annotation(title="What does a normal spatial profile add to prediction?",
     subtitle="Every test region is on a chromosome withheld during fitting. Higher Q² indicates smaller prediction errors.",
     theme=heading)
ggsave(file.path(out,"prediction.pdf"),second,device=cairo_pdf,width=10.6,height=7.7)
cat("Saved two figures and their four plot tables in",out,"\n")
