# 39_contact_reviews/section_39o3_contact_summary.R
# Which DNA changes follow their gene, and which distant contacts weaken?
# Units  gene-weighted adult DNA correlations and individual Hi-C libraries
# Inputs  39o2 pooled ranks, all 24 distant library ratios and group summaries
# Outputs  figures/contact_summary.pdf, tables/synthesis/brief_{ranks,dots,changes}.tsv
# Working directory  research/R
# Rscript 39_contact_reviews/section_39o3_contact_summary.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables/synthesis"
figure <- "39_contact_reviews/figures/contact_summary.pdf"
measured <- fread(file.path(out,"brief_contacts.tsv"))
changes <- fread(file.path(out,"preference_changes.tsv"))
comparison <- fread(file.path(out,"four_groups.tsv"))
ink <- "#132F46"
slate <- "#445F74"
colors <- c(ctrl="#155C95",mut="#903F73")

# 39o3.1  Compare rank correlation and a prediction for one position --------
# All four groups of three libraries prefer the other gene. A positive
# gap favors the same-gene partner. The final column instead asks whether
# that partner has the closer observed change in absolute points.
rows <- comparison[target %in% c("F","T")]
rows[,metric:=ifelse(target=="F","5hmCG share change","Total modified CG")]
rows[,y:=ifelse(target=="F",2,1)]
difference <- comparison[target=="F-T"]
stopifnot(nrow(rows)==2L, nrow(difference)==1L)
print(rows[,.(metric,rho_same,rho_other,rho_gap,percent_closer)])
write_precise(rows,file.path(out,"brief_ranks.tsv"))

# 39o3.2  Ratios on a linear scale show the individual library values ------
# The small vertical offsets identify the three libraries per genotype.
# The percent change on the right compares geometric group means.
setorder(measured,line,genotype,sample)
measured[,y:=5L-line+c(.23,0,-.23),by=.(line,genotype)]
levels <- changes[band %in% c("long","trans")]
levels[,y:=4L-2L*(band=="trans")-(comparison=="adult")]
levels[,descriptor:=paste(ifelse(band=="long","Cis ≥3 Mb","Trans"),comparison,sep="   /   ")]
stopifnot(all(measured$ratio>=0 & measured$ratio<=6),all(levels$completely_separated),
          all(levels$two_sided_fraction==.10))
print(levels[,.(band,comparison,control,mutant,pct,pct_lo,pct_hi)])
write_precise(measured,file.path(out,"brief_dots.tsv"))
write_precise(levels,file.path(out,"brief_changes.tsv"))

# 39o3.3  These panels answer different questions --------------------------
# The chemistry contrast holds the gene labels and distances fixed. The
# second test starts with 430 windows selected by adult control H3K27me3.
table <- ggplot(rows,aes(y=y)) +
    geom_hline(yintercept=2.54,colour="#C9DFE8") +
    annotate("text",x=c(0,.38,.56,.74,.94),y=3.05,hjust=c(0,.5,.5,.5,.5),
        label=c("Adult rank correlation","Same gene","Other gene","Same − other","Same closer"),
        colour=slate,size=3.65,fontface="bold") +
    geom_text(aes(x=0,label=metric),hjust=0,colour=ink,size=3.75,fontface="bold") +
    geom_text(aes(x=.38,label=sprintf("%.3f",rho_same)),colour=ink,size=3.75) +
    geom_text(aes(x=.56,label=sprintf("%.3f",rho_other)),colour=ink,size=3.75) +
    geom_text(aes(x=.74,label=sprintf("%+.3f",rho_gap)),colour=ink,size=3.75,fontface="bold") +
    geom_text(aes(x=.94,label=sprintf("%.1f%%",percent_closer)),colour=ink,size=3.75) +
    coord_cartesian(xlim=c(0,1.03),ylim=c(.55,3.6),expand=FALSE) +
    labs(title="A    When the other gene has stronger contacts",
         subtitle=sprintf("%s comparisons in %d genes. All four age and genotype groups favor the other side by >1.5×.",
             format(rows$rows[1],big.mark=","),rows$genes[1]),
         caption=sprintf("The two advantages differ by %+.3f [%.3f, %.3f] across chromosomes, weighting focal genes equally.",
             difference$rho_gap,difference$lo,difference$hi)) +
    theme_void(base_size=11) + theme(plot.title=element_text(face="bold",size=12,colour=ink),
        plot.subtitle=element_text(size=10,colour=slate,margin=margin(t=5,b=8)),
        plot.caption=element_text(size=10,hjust=0,colour=slate,margin=margin(t=5)),
        plot.margin=margin(8,8,8,8))
dots <- ggplot(measured,aes(ratio,y)) +
    geom_vline(xintercept=1,colour="#91AAB6",linewidth=.5) +
    geom_point(aes(colour=genotype),size=2.6) +
    geom_text(data=levels,aes(x=6.82,y=y,label=sprintf("%+.1f%%",pct)),
              colour=ink,size=3.7,fontface="bold") +
    annotate("text",x=6.82,y=4.66,label="Change",colour=slate,size=3.6,fontface="bold") +
    scale_x_continuous(breaks=0:6,limits=c(0,7.28),expand=c(0,0)) +
    scale_y_continuous(breaks=levels$y,labels=levels$descriptor,limits=c(.52,4.9)) +
    scale_colour_manual(values=colors,labels=c("Control","Mutant")) +
    labs(title="B    Distant contacts among the strongest H3K27me3 regions",
         subtitle="Each dot shows one library at the same 430 control-defined windows.",
         y=NULL,x="Observed / expected after accounting for total contacts",colour=NULL) +
    theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank(),legend.position="bottom",
        plot.title=element_text(face="bold",size=12,colour=ink),
        plot.subtitle=element_text(size=10,colour=slate,margin=margin(b=8)),
        plot.margin=margin(18,8,4,8))
page <- (table / dots) + plot_layout(heights=c(1,2.25)) +
    plot_annotation(title="What physical contacts add",
        caption=paste0("Every mutant is below every control in B. Three libraries per group give 20 label allocations.\n",
                       "The smallest two-sided allocation probability is 0.10. The change with age is uncertain."),
        theme=theme(plot.title=element_text(face="bold",colour=ink,size=17),
            plot.caption=element_text(hjust=0,colour=slate,size=9.5,lineheight=1.35),
            plot.margin=margin(16,18,15,18),plot.background=element_rect(fill="white",colour=NA)))
ggsave(figure,page,width=9.4,height=8.15,device=grDevices::cairo_pdf)
cat("Saved",figure,"and both separate comparisons in",out,"\n")
