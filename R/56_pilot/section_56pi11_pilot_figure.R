# 56_pilot/section_56pi11_pilot_figure.R
# How reproducible is the exploratory change between the two pilot pairs?
# Unit: a mouse, a paired genotype difference or a transferred coverage contrast.
# Inputs: 56pi04 pilot_mice and pilot_effects, 56pi06 pilot_shared_effects.
# Outputs: 56_pilot/figures/pilot.pdf and .png, figure_pilot_samples.tsv,
# figure_pilot_sources.tsv and the displayed positions in four panel tables.
# Working directory: research/R
# Rscript 56_pilot/section_56pi11_pilot_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
folder <- "56_pilot/figures"
dir.create(folder,showWarnings=FALSE)
read_result <- function(name) data.table::fread(file.path("56_pilot/tables",paste0("pilot_",name,".tsv.gz")),
                                  data.table=FALSE,nThread=1)
mice <- c("ctrl_3139","mut_3391","ctrl_3200","mut_3201")
groups <- c("all","stable","gain","loss")
designs <- c("both_strands","single_adjusted","one_each","paired_normal","has_common_pair")
ink <- "#1b293a"
soft <- "#526678"
colors <- c(Control="#18608a",Mutant="#b7462f")
look <- theme_minimal(base_size=11.5)+theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(colour="#dae2e9",linewidth=.32),
  plot.title=element_text(size=12.4,face="bold",colour=ink),
  axis.text=element_text(colour=ink),axis.title=element_text(colour=ink),
  legend.position="inside",legend.position.inside=c(.5,.99),
  legend.justification=c(.5,1),legend.direction="horizontal",legend.text=element_text(size=10),
  legend.margin=margin(0,0,0,0),plot.margin=margin(11,14,13,15))

# 1. Each donor has exactly two P12 screens. Show the range separately
# from the intervals on the genotype differences. Record the smallest
# number of positions used, including both observations of mouse 3201.
individual <- read_result("mice") %>% filter(mode=="both_strands",group=="gain",metric=="A",response=="pilot")
samples <- individual %>% group_by(sample) %>%
  summarise(max_n=max(n),n=min(n),minimum=min(value),maximum=max(value),screens=n(),value=mean(value),
            .groups="drop") %>% arrange(match(sample,mice))
print(samples)
stopifnot(nrow(samples)==4L,all(samples$screens==2L),identical(samples$sample,mice))
write_precise(samples,file.path(folder,"figure_pilot_samples.tsv"))
dots <- samples %>% mutate(x=c(0,.58,1.56,2.14),pair=rep(1:2,each=2),
        genotype=rep(names(colors),2),text=sprintf("%.2f",value),
        label=paste0(sub(".*_","",sample),"\n",format(n,big.mark=",",trim=TRUE)))
write_precise(dots,file.path(folder,"mouse_positions.tsv"))
A <- ggplot(dots,aes(x,value,colour=genotype))+
   geom_line(aes(group=pair),linewidth=.6,colour="#bac6d0")+
   geom_linerange(aes(ymin=minimum,ymax=maximum),linewidth=.7,show.legend=FALSE)+geom_point(size=3)+
   geom_text(aes(y=maximum+.22,label=text),vjust=0,fontface="bold",size=3.7,show.legend=FALSE)+
   scale_colour_manual(NULL,values=colors,breaks=names(colors),labels=c("Control","Bap1 mutant"))+
   scale_x_continuous(breaks=dots$x,labels=dots$label)+
   coord_cartesian(xlim=c(-.42,2.55),ylim=c(0,5.55),expand=FALSE)+
   labs(title="A    Normal gains, both strands observed",y="Strand slope (points per score SD)",
        x="Mouse ID and minimum paired CpGs")+look+theme(panel.grid.major.x=element_blank())

# 2. A single table supports the three remaining panels. Compare
# the pair differences against the per-mouse values before drawing.
effects <- read_result("effects") %>% filter(result=="mutant_minus_control",response=="pilot",
                 metric %in% c("A","shift_A"),group %in% groups,mode %in% designs)
shared <- read_result("shared_effects") %>% filter(group=="gain",feature=="A",coverage=="pilot",
      response %in% c("pilot","naive"),
      mode %in% c("same_observed","transfer_age7_difference","transfer_age79_difference")) %>%
  mutate(metric=feature)
source_data <- bind_rows(effects,shared)
primary <- filter(effects,mode=="both_strands",group=="gain",metric=="A")
stopifnot(nrow(primary)==1L,max(abs(samples$value[c(2,4)]-samples$value[c(1,3)]-
          c(primary$pair1,primary$pair2)))<1e-8,!anyDuplicated(source_data[c("mode","group","metric","response")]))
write_precise(source_data,file.path(folder,"figure_pilot_sources.tsv"))
# The reference line is zero difference. Keep the sign and scale
# in points per SD of the single-orientation biochemical score.
intervals <- list(geom_vline(xintercept=0,linetype=2,colour=soft,linewidth=.38),
    geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.62,show.legend=FALSE),geom_point(size=2.6))
comparison <- look+theme(panel.grid.major.y=element_blank(),
   legend.background=element_rect(fill="white",colour=NA),legend.margin=margin(0,5,0,5))
axis <- "Mutant − control slope (points per SD)"
regional <- effects %>% filter(metric=="A",mode %in% designs[1:2]) %>%
  mutate(y=match(group,groups)-1+if_else(mode=="both_strands",-.125,.125))
write_precise(regional,file.path(folder,"regional_positions.tsv"))
B <- ggplot(regional,aes(value,y,colour=mode))+intervals+
   scale_x_continuous(breaks=-6:1)+
   scale_colour_manual(NULL,values=c(both_strands=ink,single_adjusted="#007b69"),
                         labels=c("Both strands","Includes single strands"))+
   scale_y_reverse(breaks=0:3,labels=c("All","Stable","Gain","Loss"))+
   coord_cartesian(xlim=c(-6,1.57),ylim=c(-1.26,3.5),expand=FALSE)+
   labs(title="B    Genotype difference by normal trajectory",x=axis,y=NULL)+comparison

# 3. Compare the two estimators on shared sides. The last two rows
# change the masks alone, holding each age-specific profile fixed.
transfer <- data.frame(mode=c("same_observed","same_observed","transfer_age7_difference","transfer_age79_difference"),
       response=c("pilot","naive","pilot","pilot"),y=0:3,
       label=c("Opposite batch","No subtraction","7-week control","79-week control")) %>%
   inner_join(shared,by=c("mode","response"),relationship="one-to-one") %>%
   mutate(color=if_else(y<2,ink,soft),text=sub("-","−",sprintf("%+.2f",value),fixed=TRUE))
print(transfer[c("label","value","lo","hi")])
write_precise(transfer,file.path(folder,"transfer_positions.tsv"))
C <- ggplot(transfer,aes(value,y,colour=color))+intervals+
   scale_x_continuous(breaks=seq(-3,1,.5))+
   geom_hline(yintercept=1.5,colour="#dae2e9",linewidth=.38)+
   geom_text(aes(x=hi+.10,label=text),hjust=0,fontface="bold",size=3.5)+scale_colour_identity()+
   scale_y_reverse(breaks=0:3,labels=transfer$label)+
   coord_cartesian(xlim=c(-3.04,1.1),ylim=c(-.55,3.58),expand=FALSE)+
   labs(title="C    Do coverage differences explain the result?",x="Difference in strand slope (points per SD)",y=NULL)+comparison

# 4. The +21 displacement in the original model preceded the broader
# control series in 56pi09–10. Display both terms of that one model.
settings <- c("both_strands","one_each","paired_normal","single_adjusted")
scores <- effects %>% filter(group=="gain",mode %in% settings) %>%
  mutate(y=match(mode,settings)-1+if_else(metric=="A",-.13,.13))
write_precise(scores,file.path(folder,"shift_positions.tsv"))
D <- ggplot(scores,aes(value,y,colour=metric))+intervals+
    scale_x_continuous(breaks=seq(-3,1,.5))+
    scale_colour_manual(NULL,values=c(A=ink,shift_A="#a4aaaf"),labels=c("At CpG","Shifted score"))+
    scale_y_reverse(breaks=0:3,labels=c("Both strands","One call per side","Shared with He","Add single strands"))+
    coord_cartesian(xlim=c(-3.45,1),ylim=c(-1.29,3.55),expand=FALSE)+
    labs(title="D    Normal gains, sequence shifted by 21 bp",x=axis,y=NULL)+comparison
stopifnot(nrow(regional)==8L,nrow(transfer)==4L,nrow(scores)==8L)
description <- paste("A averages two P12 screens per mouse and shows their range. B–D omit chromosomes and hold all four mice fixed.",
   "C starts from strands observed in both animals, then applies their coverage to the same normal profile at each age.",
   "D requires both strands in all four He WGBS libraries for the shared comparison. The two strands may come from different molecules.",sep="\n")
plot <- ((A+B)/(C+D))+plot_annotation(
    title="Both Bap1 mutant mice show weaker alignment with DNMT3A sequence preference",
    subtitle="Adult cerebellum   •   Pilot WGBS   •   Two males per genotype   •   Slopes relate strand differences in modified CG to strand differences in sequence score.",
    caption=description,theme=theme(plot.title=element_text(size=17,face="bold",colour=ink),
      plot.subtitle=element_text(size=11,colour=soft),plot.margin=margin(14,16,14,16),
      plot.caption=element_text(hjust=0,size=10,colour=soft,lineheight=1.2)))
ggsave(file.path(folder,"pilot.pdf"),plot,width=13.5,height=9.5,device=cairo_pdf)
ggsave(file.path(folder,"pilot.png"),plot,width=13.5,height=9.5,dpi=160)
cat("Mouse, regional, transfer and shifted estimates saved in",folder,"\n")
