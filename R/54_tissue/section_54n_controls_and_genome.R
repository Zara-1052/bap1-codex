# 54_tissue/section_54n_controls_and_genome.R
# Is the strand pattern in the methylated spike also present in mouse DNA?
# Unit: one P21 library. The same 16 libraries appear in all three panels.
# Inputs: 54j–m final pUC19, lambda, per-dyad and genomic estimates.
# Outputs: 54_tissue/tables/gu_display.tsv, gu_plot_points.tsv and
# figures/gu_controls.pdf and .png
# Working directory: research/R
# Rscript 54_tissue/section_54n_controls_and_genome.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/precision.R")
tables <- "54_tissue/tables"
figures <- "54_tissue/figures"
dir.create(figures,showWarnings=FALSE)
read_table <- function(file) data.table::fread(file.path(tables,file),nThread=1L,data.table=FALSE)
spike <- read_table("gu_spike_final.tsv")
slopes <- read_table("gu_spike_slopes_final.tsv")
genome <- read_table("genomic_strands_complete.tsv.gz")
sites <- read_table("gu_positive_final.tsv.gz")
keys <- c("run","material","genotype","rep")
groups <- c("WT","3a1KO","3a2KO","3a1dN")
labels <- c("WT","Dnmt3a1\nknockout","Dnmt3a2\nknockout","N-terminal\ndeletion")
colours <- c(cortex="#2B6A90",neurons="#AC4B25")

# 1. Pair the methylated and unmethylated controls within each
# run. The plasmid retention slope compares opposing strands of
# the same CpG using an external oxidation preference score.
puc <- filter(spike,name=="plasmid_puc19c",cg==1,method=="main")
lambda <- spike %>% filter(name=="phage_lambda",cg==1,method=="main") %>%
    select(all_of(keys),lambda_opportunities=opportunities,lambda_kept=kept,lambda_fraction=fraction)
within <- slopes %>% filter(weight=="within_dyads",model=="oxidation",feature=="TM",
                            material!="Ferguson") %>%
    select(all_of(keys),pUC19_slope=value,pUC19_n=n)
display <- puc %>% inner_join(lambda,by=keys,relationship="one-to-one") %>%
   mutate(pUC19_percent=100*fraction) %>% inner_join(within,by=keys,relationship="one-to-one")

# 2. Use the genomic rule that prefers R1 separately for each strand.
# Include the one-SD screen and shifted sequence as distinct diagnostics.
for (term in c("marginal_TM","gap","shifted_negative")) {
  extra <- if (term=="gap") c("dyads","strong","higher","lower","ties") else character()
  x <- genome %>% filter(rule=="either",quantity==term) %>%
    select(all_of(keys),value,lo,hi,all_of(extra))
  names(x)[match(c("value","lo","hi"),names(x))] <- paste0(term,c("","_lo","_hi"))
  display <- inner_join(display,x,by=keys,relationship="one-to-one")
}
stopifnot(nrow(display)==16L,all(table(display$genotype,display$material)==2L),
          all(display$strong==display$higher+display$lower+display$ties))
print(display %>% group_by(material) %>%
    summarise(across(c(opportunities,kept,fragments,lambda_kept,lambda_opportunities,dyads,strong),sum)))
print(display %>% group_by(material) %>%
    summarise(across(c(pUC19_percent,pUC19_slope,gap,marginal_TM,shifted_negative),mean)))
print(genome %>% filter(quantity=="marginal_TM") %>% group_by(rule,material) %>%
    summarise(low=min(value),mean=mean(value),high=max(value),.groups="drop"))
print(spike %>% filter(method=="remove_hot",name=="plasmid_puc19c",cg==1) %>%
    group_by(material) %>% summarise(percent=100*mean(fraction)))
write_precise(display,file.path(tables,"gu_display.tsv"))

# 3. Recompute the plasmid slope by covariance divided by variance.
# This isolates a change in direction or in the paired denominator.
for (i in seq_len(nrow(display))) {
  x <- sites[sites$run==display$run[i], ]
  paired <- x %>% mutate(percent=100*kept/opportunities) %>%
    select(dyad,reverse,percent,TM) %>% tidyr::pivot_wider(names_from=reverse,values_from=c(percent,TM)) %>%
    filter(complete.cases(.))
  slope <- with(paired,cov(percent_0-percent_1,TM_0-TM_1)/var(TM_0-TM_1))
  stopifnot(nrow(paired)==display$pUC19_n[i],abs(slope-display$pUC19_slope[i])<1e-7,
            sum(x$kept)==display$kept[i],sum(x$opportunities)==display$opportunities[i])
}

# 4. The position offset separates the two replicates and materials.
# Only the genomic panel has chromosome intervals. The 2M prefix
# overlaps the time range of the 8M genomic screen.
points <- display %>% mutate(x=match(genotype,groups)-1+if_else(material=="cortex",-.175,.175)+
                                  if_else(rep==1,-.048,.048))
write_precise(points,file.path(tables,"gu_plot_points.tsv"))
axes <- list(scale_x_continuous(breaks=0:3,labels=labels,limits=c(-.52,3.52),expand=c(0,0)),
   scale_colour_manual(values=colours,labels=c("Whole cortex","Sorted neuronal nuclei")),
   theme_minimal(base_size=11),
   theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),axis.title.x=element_blank(),
         axis.text.x=element_text(size=9),plot.title=element_text(face="bold",size=12),
         legend.title=element_blank(),legend.position="top",plot.margin=margin(8,10,9,10)))
slope_axis <- list(geom_hline(yintercept=0,colour="#697482",linewidth=.45),
    scale_y_continuous(breaks=seq(0,25,5),limits=c(-4,28),expand=c(0,0)),
    ylab("Strand difference per score SD (points)"))
A <- ggplot(points,aes(x,pUC19_percent,colour=material))+axes+
  geom_point(size=2.9)+scale_y_continuous(breaks=seq(70,100,5),limits=c(65,103),expand=c(0,0))+
  labs(title="A   Methylated control",y="pUC19 CG retaining C (%)")
B <- ggplot(points,aes(x,pUC19_slope,colour=material))+axes+slope_axis+
  geom_point(size=2.9)+ggtitle("B   Control DNA")
C <- ggplot(points,aes(x,marginal_TM,colour=material))+axes+slope_axis+
  geom_linerange(aes(ymin=marginal_TM_lo,ymax=marginal_TM_hi),linewidth=.8,show.legend=FALSE)+
  geom_point(size=2.9)+ggtitle("C   Mouse genomic DNA")
chart <- (A+B+C)+plot_layout(guides="collect")+
  plot_annotation(title="Strand differences in control DNA recur in the sorted neuronal libraries",
    subtitle="Gu et al.   /   P21 cortex   /   Each point represents one EM-seq library",
    caption=paste("A and B use four blocks totaling 32 million pairs per library. B compares 94 to 173 pUC19 dyads per library.",
       "In B and C, a positive slope means more apparent modification on the strand favored by the in vitro TET score.",
       "C uses the first 8 million pairs. Bars show 95% chromosome intervals. Cell composition and preparation can both differ.",sep="\n"),
    theme=theme(plot.title=element_text(face="bold",size=16,colour="#203548"),
      plot.subtitle=element_text(size=11,colour="#465768"),plot.caption=element_text(hjust=0,size=10,lineheight=1.22),
      plot.margin=margin(12,15,12,15))) & theme(legend.position="top")
ggsave(file.path(figures,"gu_controls.pdf"),chart,width=12.7,height=5.55,device=cairo_pdf)
ggsave(file.path(figures,"gu_controls.png"),chart,width=12.7,height=5.55,dpi=160,bg="white")
cat("Saved paired assay and control figure in",figures,"\n")
