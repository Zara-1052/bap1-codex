# 65_histones/05_placement/section_65x3_placement_consequences.R
# Which apparent excesses become deficits under legal placement?
# Unit    An oriented comparison of different groups or an illustrative pair count.
# Inputs  65x2 expectations, 65x simulations, 65w5 historical display values.
# Outputs 65_histones/05_placement/tables/{changes,star_counts}.tsv,
#         figures/{expected_counts.tsv,placement.pdf}.
# From research/R in cleave run
# Rscript 65_histones/05_placement/section_65x3_placement_consequences.R

suppressPackageStartupMessages(library(ggplot2))
source("shared/precision.R")
folder <- "65_histones/05_placement"
out <- file.path(folder,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- read.delim(file.path(folder,"tables/pair_expectations.tsv"))
simulated <- read.delim(file.path(folder,"tables/simulated.tsv"))
old <- read.delim(file.path(folder,"history/spatial_display.tsv"))
data.table::setDTthreads(1L)

# 1. Keep the same supported observed pairs on both sides. The
# historical star refers to all staged queries, potentially a larger
# population. It is retained only to explain the old figure.
id <- c("study","geometry","query","target")
x <- merge(d,old[c(id,"padj","stars")],by=id,all.x=TRUE)
stopifnot(nrow(x)==nrow(d),!anyNA(x$padj))
cross <- subset(x,different_group)
cross$old_excess <- cross$pairs-cross$prefix_expected
cross$legal_excess <- cross$pairs-cross$legal_expected
cross$excess_to_deficit <- cross$old_excess>0 & cross$legal_excess<0
cross$deficit_to_excess <- cross$old_excess<0 & cross$legal_excess>0
cross$old_star <- cross$padj<.05
cross$starred_reversal <- cross$old_star & cross$reverses
stopifnot(all(cross$reverses==(cross$excess_to_deficit | cross$deficit_to_excess)))
summary <- aggregate(cbind(cells=rep(1L,nrow(cross)),old_star,reverses,excess_to_deficit,
                      deficit_to_excess,starred_reversal)~study+geometry,cross,sum)
print(summary)
write_precise(cross,file.path(folder,"tables/changes.tsv"))
write_precise(summary,file.path(folder,"tables/star_counts.tsv"))

# 2. Compare the two orientations of the same overlap. Select the
# four loss/loss and gain/gain examples plus three H2A.Z checks.
examples <- data.frame(query=c("Dev_up","GenoLate_up","Dev_dn","GenoLate_dn",
     "glH2Az_up","glH2Az_dn","glH2Azub_up"),
  target=c("GenoLate_up","Dev_up","GenoLate_dn","Dev_dn",rep("glK119ub_up",3)),
  label=c("Developmental Ub gain → adult Ub gain","Adult Ub gain → developmental Ub gain",
          "Developmental Ub loss → adult Ub loss","Adult Ub loss → developmental Ub loss",
          "Adult H2A.Z gain → adult Ub gain","Adult H2A.Z loss → adult Ub gain",
          "Adult H2A.Zub gain → adult Ub gain"),order=7:1)
a <- merge(examples,subset(cross,geometry=="fullpeak"),by=c("query","target"))
values <- merge(a,simulated[c("study","query","target","low","high")],by=c("study","query","target"))
stopifnot(nrow(values)==7L,!anyNA(values$low),all(values$archived_n==values$n))
values$label <- factor(values$label,values$label[order(values$order)])
print(values[c("query","target","pairs","prefix_expected","legal_expected","low","high")])
write_precise(values,file.path(out,"expected_counts.tsv"))
# The stochastic interval concerns reassignment of the observed
# widths. It is not an interval for a biological treatment effect.
plot <- ggplot(values,aes(y=label))+
  geom_segment(aes(x=prefix_expected,xend=legal_expected,yend=label),colour="#A9B9BE",linewidth=.6)+
  geom_point(aes(x=prefix_expected,colour="Historical expectation",shape="Historical expectation"),size=3.2)+
  geom_segment(aes(x=low,xend=high,yend=label,colour="Legal expectation"),linewidth=1.3)+
  geom_point(aes(x=legal_expected,colour="Legal expectation",shape="Legal expectation"),size=3.5)+
  geom_point(aes(x=pairs,colour="Observed",shape="Observed"),size=3.3)+
  scale_x_continuous(limits=c(0,6800),breaks=seq(0,6000,1000),
                     labels=function(x) format(x,big.mark=",",trim=TRUE))+
  scale_colour_manual(values=c("Historical expectation"="#A04928","Legal expectation"="#117471","Observed"="#163347"))+
  scale_shape_manual(values=c("Historical expectation"=4,"Legal expectation"=17,"Observed"=16))+
  labs(title="The expected overlap depends on which set moves",
       subtitle="Arrows point from the relocated query to the fixed target. Ub denotes H2AK119ub.",
       x="Overlapping pairs",y=NULL,colour=NULL,shape=NULL,
       caption=paste0("Teal bars span the middle 95% of 512 legal placements per query set. The triangles give the analytic expectation.\n",
          "The historical sampler allowed placements in repeated chromosome prefixes. No replacement P values are attached."))+
  theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
     axis.text=element_text(colour="#163347"),legend.position="bottom",
     plot.title=element_text(face="bold",size=15),plot.caption=element_text(hjust=0),
     plot.margin=margin(14,16,12,12))
ggsave(file.path(out,"placement.pdf"),plot,width=11.2,height=5.7,device=cairo_pdf,bg="white")
cat("Saved",nrow(cross),"cross-group comparisons and the placement figure in",out,"\n")
