# 29_sides/section_29s29_redistribution_figure.R
# Does a fixed-weight change of position explain the whole pooled H3K27me3 difference?
# Unit    one weighted summit or gene contribution, share or age effect
# Inputs  29s28 decomposition, share and point tables
# Outputs 29_sides/figures/ redistribution.pdf, redistribution.png and redistribution_initial.pdf
# From research/R in mariner_env run
# Rscript 29_sides/section_29s29_redistribution_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
tables <- "29_sides/tables"
out <- "29_sides/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bars <- fread(file.path(tables,"redistribution_bars.tsv"),colClasses=list(character="label"))
dots <- fread(file.path(tables,"redistribution_dots.tsv"))
fixed <- fread(file.path(tables,"redistribution_plot_fixed.tsv"))
regions <- c("inner","near","outer","gene")
labels <- c("1–2 kb","3–10 kb","11–50 kb","Gene interiors")
size <- fixed[age=="early"][match(regions,region),n]
rows <- paste0(labels,"  (",format(size,big.mark=",",trim=TRUE),")")
ink <- "#182F43"
quiet <- "#506375"
teal <- "#10616A"
pale <- "#9ABED2"
age_color <- c(early="#196E8D",adult="#872E59")
style <- theme_minimal(base_size=11) +
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink),axis.title=element_text(size=10),
        plot.title=element_text(size=13,face="bold",margin=margin(b=4)),
        plot.subtitle=element_text(size=10,colour=quiet,margin=margin(b=7)),
        panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#DFE8EB",linewidth=.35),
        plot.margin=margin(11,13,9,15),plot.title.position="plot",legend.title=element_blank(),
        legend.position="bottom",legend.text=element_text(size=9))

# 29s29.1  Stack the two contributions and display the total interval ----
# Both components are in log2 units. The black line recomputes the
# total after excluding each chromosome once.
decomposition <- function(age_name,title,subtitle,initial) {
  d <- bars[age==age_name & metric!="total"]
  total <- bars[age==age_name & metric=="total"]
  d[,size:=if (initial) original_size else text_size]
  ggplot(d) +
    geom_rect(aes(xmin=last,xmax=first,ymin=y-.24,ymax=y+.24,fill=metric)) +
    geom_text(aes(x=(first+last)/2,y=y,label=label,size=size/2.845,
             colour=ifelse(metric=="within","white",ink)),fontface="bold") +
    geom_segment(data=total,aes(x=chr_lo,xend=chr_hi,y=y-.31,yend=y-.31),colour=ink,linewidth=.5) +
    geom_point(data=total,aes(estimate,y-.31),colour=ink,size=1.8) +
    geom_vline(xintercept=0,colour=quiet,linewidth=.4) +
    scale_size_identity() + scale_colour_identity() +
    scale_fill_manual(values=c(within=teal,amount=pale),limits=c("within","amount"),
                     labels=c("Position within loci","Relative amount from each locus")) +
    scale_x_continuous(limits=c(-.71,.014),breaks=(-7:0)/10,expand=c(0,0)) +
    scale_y_continuous(limits=c(-.62,3.57),breaks=0:3,labels=rev(rows),expand=c(0,0)) +
    labs(title=title,subtitle=subtitle,x="Change in H3K27me3 log2(high / low)",y=NULL) +
    style + theme(panel.grid.major.y=element_blank())
}

# 29s29.2  Compare the individual libraries at fixed site weights ----
# Each short line gives the mean of four samples. The two display
# versions preserve different horizontal point spreads.
library_plot <- function(initial) {
  d <- copy(dots)
  if (initial) d[,c("x","size"):=list(original_x,original_size)]
  means <- d[,.(mean=mean(measure)),by=center]
  d[,group:=paste(age,condition)]
  keys <- c("early ctrl","early mut","adult ctrl","adult mut")
  groups <- c("P12 control","P12 mutant","Adult control","Adult mutant")
  ggplot(d,aes(x,measure)) +
    geom_hline(yintercept=50,colour=quiet,linewidth=.4) +
    geom_segment(data=means,aes(x=center-.06,xend=center+.06,y=mean,yend=mean),
                 inherit.aes=FALSE,colour=ink,linewidth=.65) +
    geom_point(aes(shape=group,colour=group,fill=group),size=sqrt(unique(d$size))*.49,stroke=.75) +
    scale_shape_manual(values=c(21,21,22,22),limits=keys,labels=groups) +
    scale_colour_manual(values=rep(unname(age_color),each=2L),limits=keys,labels=groups) +
    scale_fill_manual(values=c("white",unname(age_color[1L]),"white",unname(age_color[2L])),
                      limits=keys,labels=groups) +
    scale_y_continuous(limits=c(41,53),breaks=seq(42,52,by=2)) +
    scale_x_continuous(limits=c(-.53,3.53),breaks=0:3,labels=labels,expand=c(0,0)) +
    labs(title="C     Share in each library",subtitle="Open points show controls. Filled points show mutants.",
         x=NULL,y="H3K27me3 on the high side (%)") +
    style + theme(panel.grid.major.x=element_blank())
}

# 29s29.3  Distinguish uncertainty across libraries from chromosome support ----
show <- fixed[age %in% c("early","adult")]
show[,y:=4L-match(region,regions)+ifelse(age=="early",.155,-.155)]
estimates <- ggplot(show,aes(estimate,y,colour=age,shape=age)) +
  geom_vline(xintercept=0,colour=quiet,linewidth=.4) +
  geom_errorbar(aes(xmin=low,xmax=high),orientation="y",width=0,linewidth=.65) +
  geom_point(size=2.9) +
  scale_colour_manual(values=age_color,limits=names(age_color),labels=c("P12","Adult")) +
  scale_shape_manual(values=c(16,15),limits=names(age_color),labels=c("P12","Adult")) +
  scale_x_continuous(limits=c(-4.55,1),breaks=-4:1,expand=c(0,0)) +
  scale_y_continuous(limits=c(-.55,3.56),breaks=0:3,labels=rev(labels),expand=c(0,0)) +
  labs(title="D     Genotype difference in fixed-weight share",
       subtitle="95% intervals come from the sex and collection models.",
       x="Mutant − control (percentage points)",y=NULL) +
  style + theme(panel.grid.major.y=element_blank())
for (initial in c(FALSE,TRUE)) {
  a <- decomposition("adult","A     Adult H3K27me3 response","Contributions to the pooled log ratio.",initial)
  b <- decomposition("adult_minus_early","B     Adult minus P12 response",
                     "Black points and 95% chromosome intervals show the total.",initial)
  c <- library_plot(initial)
  title <- if (initial) "A smaller share of H3K27me3 falls on the higher H3K36me2 side after Bap1 loss" else
        "After Bap1 loss, a higher H3K36me2 response predicts a smaller share of H3K27me3"
  display <- (a+b)/(c+estimates) +
    plot_annotation(title=title,
      subtitle="High and low refer to adult H3K36me2 change on opposite sides of a summit or inside the same gene.",
      caption=paste("Mouse cerebellum. Each age includes four controls and four mutants. Parentheses give weighted site or gene counts.",
             "Summit distances count 1 kb tiles. Gene interiors use 25 kb blocks and do not require an H2AK119ub gain.",sep="\n"),
      theme=theme(plot.title=element_text(size=16,face="bold",colour=ink),
                  plot.subtitle=element_text(size=11,colour=quiet),
                  plot.caption=element_text(size=10,hjust=0,colour=quiet),plot.margin=margin(15,18,12,18)))
  path <- file.path(out,if (initial) "redistribution_initial" else "redistribution")
  ggsave(paste0(path,".pdf"),display,device=cairo_pdf,width=13.3,height=9.8,bg="white")
  if (!initial) ggsave(paste0(path,".png"),display,width=13.3,height=9.8,dpi=160,bg="white")
  cat("Saved",path,"\n")
}
