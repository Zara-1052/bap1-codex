# 39_contact_reviews/section_39o1_contact_choice.R
# When Hi-C favors another gene, does the focal 5hmCG response still follow its own?
# Unit  a 5 kb focal interval and two equally distant partners
# Inputs  38o2 control comparisons, 39e–f matched pairs and omitted-chromosome intervals
# Outputs  figures/contact_choice.pdf, tables/synthesis/contact_{ranges,matched,
#          geometry,labels}.tsv
# Working directory  research/R
# Rscript 39_contact_reviews/section_39o1_contact_choice.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
input <- "39_contact_reviews/tables"
out <- file.path(input,"synthesis")
dir.create(out,showWarnings=FALSE)
figure <- "39_contact_reviews/figures/contact_choice.pdf"
control <- fread("38_gene_contacts/tables/repeat_grid.tsv")
matched <- fread(file.path(input,"exact.tsv"))
support <- fread(file.path(input,"paired_support.tsv"))
targets <- c(F="5hmCG share",T="Total modified CG")
colors <- c(F="#903F73",T="#155C95")
ink <- "#132F46"
muted <- "#445F74"

# 39o1.1  Define the plotted contrast with a diagram -----------------------
# The cartoon uses arbitrary drawing units. The two partner bins are at
# equal distances from the center. The calculations in 38v1 use mm10
# positions recovered from measured intervals on the same chromosome.
cartoon <- data.table(x=c(.165,.5,.835),name=c("Same gene","Focal bin","Other gene"),
                      colour=c("#087962",ink,"#BA5709"))
stopifnot(abs(diff(diff(cartoon$x)))<1e-12)
write_precise(cartoon,file.path(out,"contact_geometry.tsv"))

# 39o1.2  Separate weak and strong control preferences at P13 --------------
# Each focal gene has one vote in a group, even when it has many bins.
# The gene counts overlap across groups. A positive gap means the
# correlation is higher for the same-gene partner.
all <- control[group=="all" & target=="F" & stat=="rho_gap"]
ranges <- control[stat=="rho_gap" & target %in% names(targets) & startsWith(group,"range")]
ranges[, bin := as.integer(sub("^range","",group))]
ranges[, x := bin + ifelse(target=="F",-.065,.065)]
labels <- unique(ranges[,.(bin,group,genes,rows)])[order(bin)]
stopifnot(nrow(labels)==6L,identical(labels$bin,0:5),sum(labels$rows)==all$rows)
labels[, favored := rep(c("Other gene","Same gene"),each=3L)]
labels[, ratio := c("≥2×","1.5–2×","1–1.5×","1–1.5×","1.5–2×","≥2×")]
labels[, text := paste0(ratio,"\n",format(genes,big.mark=",",trim=TRUE))]
print(labels)
write_precise(ranges,file.path(out,"contact_ranges.tsv"))
write_precise(labels,file.path(out,"contact_labels.tsv"))

# 39o1.3  Compare opposite choices within the same gene pair and distance -
# This is a selected subset of the first comparison. Its interval uses
# fresh ranks at each omission. Panel A keeps the full-data ranks fixed.
both <- matched[selection=="strong" & matching=="lag" & target %in% names(targets) &
                favored %in% c("same","other")]
paired <- support[selection=="strong" & matching=="lag"]
stopifnot(nrow(both)==4L,uniqueN(paired$genes)==1L,uniqueN(paired$partners)==1L)
both[, x := as.integer(favored=="same") + ifelse(target=="F",-.118,.118)]
print(paired[,.(favored,genes,partners,n,genomic_kb)])
print(both[,.(target,favored,estimate,lower,upper)])
write_precise(both,file.path(out,"contact_matched.tsv"))

# 39o1.4  Put both sampling rules on a common correlation scale ------------
# Small separation of the two symbols along x is for display only.
diagram <- ggplot(cartoon) +
    annotate("segment",x=.02,xend=.98,y=.46,yend=.46,colour="#C9DFE8",linewidth=1.8) +
    annotate("segment",x=.02,xend=.635,y=.46,yend=.46,colour="#087962",linewidth=2) +
    annotate("segment",x=.74,xend=.98,y=.46,yend=.46,colour="#BA5709",linewidth=2) +
    geom_point(aes(x,.46,fill=colour),shape=22,size=5.7,colour="white") +
    geom_text(aes(x,.12,label=name,colour=colour),fontface="bold",size=3.7) +
    annotate("segment",x=c(.165,.5),xend=c(.5,.835),y=.724,yend=.724,
        arrow=grid::arrow(length=grid::unit(1.9,"mm"),ends="both"),colour=muted,linewidth=.45) +
    annotate("text",x=.5,y=.92,label="Equal distance",size=3.45,colour=muted) +
    scale_colour_identity()+scale_fill_identity()+coord_cartesian(xlim=c(0,1),ylim=c(0,1))+theme_void()
definition <- ggplot() +
    annotate("text",x=.02,y=.71,hjust=0,label="Compare adult mutant minus control at 5 kb.",size=4,
        fontface="bold",colour=ink) +
    annotate("text",x=.02,y=.27,hjust=0,label=paste0("A positive difference favors the partner in the same gene.\n",
             "Zero means equal rank correlations."),colour=muted,size=3.55,lineheight=1.12) +
    coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE)+theme_void()
style <- theme_minimal(base_size=11) +
    theme(panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          plot.title=element_text(face="bold",colour=ink,size=12),
          plot.subtitle=element_text(size=10,colour=muted,margin=margin(b=10)),
          axis.title.x=element_text(colour=muted,size=10.5,margin=margin(t=9)),
          legend.title=element_blank(),legend.position="bottom",plot.margin=margin(9,11,5,9))
left <- ggplot(ranges,aes(x,value,colour=target)) +
    geom_hline(yintercept=0,colour="#91AAB6") +
    geom_vline(xintercept=2.5,linetype=2,colour="#91AAB6") +
    geom_errorbar(aes(ymin=lo,ymax=hi),width=.12,linewidth=.65) +
    geom_point(aes(shape=target),size=2.9) +
    scale_colour_manual(values=colors,labels=targets) + scale_shape_manual(values=c(F=16,T=15),labels=targets) +
    scale_x_continuous(breaks=0:5,labels=labels$text,limits=c(-.48,5.48)) +
    scale_y_continuous(breaks=seq(-.2,.6,.2),limits=c(-.21,.60)) +
    labs(title="A    Contact preference in P13 controls",
         subtitle=sprintf("%s comparisons in %s genes. Counts below show genes per group.",
            format(all$rows,big.mark=","),format(all$genes,big.mark=",")),
         x="Other gene favored                              Same gene favored",
         y="Rank correlation difference\nsame gene minus other gene") + style
right <- ggplot(both,aes(x,estimate,colour=target)) +
    geom_hline(yintercept=0,colour="#91AAB6") +
    geom_errorbar(aes(ymin=lower,ymax=upper),width=.13,linewidth=.65) +
    geom_point(aes(shape=target),size=2.9) +
    scale_colour_manual(values=colors,labels=targets) + scale_shape_manual(values=c(F=16,T=15),labels=targets) +
    scale_x_continuous(breaks=0:1,labels=c("Other gene","Same gene"),limits=c(-.55,1.55)) +
    scale_y_continuous(breaks=seq(-.2,.6,.2),limits=c(-.21,.60)) +
    labs(title=sprintf("B    The same %d focal genes",paired$genes[1]),subtitle="Both choices at the same separation.",
         x="Favored by more than 1.5×",y=NULL) + style
upper <- diagram | definition
lower <- (left | right) + plot_layout(widths=c(1.9,1),guides="collect") & theme(legend.position="bottom")
page <- (upper / lower) + plot_layout(heights=c(1,3.5)) +
    plot_annotation(title="Does the DNA response follow the gene or the contact?",
      subtitle="The same-gene advantage for 5hmCG share persists even where control Hi-C favors the other gene.",
      caption=paste0("Estimates average the two assignments of adult DNA batches to focal and partner bins. ",
                     "Genes can contribute to several groups.\n",
                     "Whiskers give 95% chromosome intervals, with full-data ranks in A and ranks recalculated after each omission in B."),
      theme=theme(plot.title=element_text(face="bold",colour=ink,size=17),plot.subtitle=element_text(size=11),
         plot.caption=element_text(hjust=0,size=9.5,lineheight=1.35),plot.margin=margin(16,19,15,19),
         plot.background=element_rect(fill="white",colour=NA)))
ggsave(figure,page,width=12.3,height=7.4,device=grDevices::cairo_pdf)
cat("Saved",figure,"and exact plotting data in",out,"\n")
