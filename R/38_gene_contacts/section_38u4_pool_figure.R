# 38_gene_contacts/section_38u4_pool_figure.R
# Is the widening within highly acetylated genes supported by both DNA assays?
# Unit  a pool-specific 5hmCG difference, or a gene's high-minus-low change
# Inputs  38u1 pool comparisons and 38u2b measured CpGs common to both assays
# Outputs  figures/pool_contrasts.pdf and tables/synthesis/brief_*.tsv
# Working directory  research/R
# Rscript 38_gene_contacts/section_38u4_pool_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
out <- "38_gene_contacts/tables/synthesis"
figure <- "38_gene_contacts/figures/pool_contrasts.pdf"
levels <- fread(file.path(out,"contrast_levels.tsv"))
groups <- fread(file.path(out,"contrast_groups.tsv"))
fifths <- fread(file.path(out,"contrast_fifths.tsv"))
chemistry <- fread(file.path(out,"contrast_table.tsv"))
assays <- fread(file.path(out,"assay_contrasts.tsv"))
pools <- c("F1","F2","M1","M2")
ink <- "#132F46"
blue <- "#155C95"
pink <- "#903F73"

# 38u4.1  Place the eight pool measurements behind each pair of means -------
# The compact display reorients the comparison horizontally. Offsets
# depend only on pool order and are common to the two genotypes.
levels[, y := ifelse(group=="between",2,1)]
means <- melt(levels,id.vars=c("group","y"),measure.vars=c("ctrl","mut"),
              variable.name="genotype",value.name="gap")
means[, left := gap < max(gap),by=group]
means[, text_x := ifelse(left,gap-.65,gap+.65)]
individuals <- melt(levels,id.vars=c("group","y"),
    measure.vars=c(paste0("C_",pools),paste0("M_",pools)),
    variable.name="sample",value.name="gap")
individuals[, genotype := ifelse(startsWith(as.character(sample),"C_"),"ctrl","mut")]
individuals[, pair := sub("^._","",sample)]
individuals[, y := y + c(12,7,-7,-12)[match(pair,pools)]/52]
print(means[,.(group,genotype,gap)])
write_precise(means,file.path(out,"brief_means.tsv"))
write_precise(individuals,file.path(out,"brief_pools.tsv"))

# 38u4.2  Restrict to the background CpGs measured by EM and evoC ----------
# The shared panel measures total modification in the same eight adult
# pools. It cannot distinguish 5mCG from 5hmCG by EM alone. The difference
# between the two methods is paired before chromosome deletion.
same <- assays[comparison=="random1" & ranking=="ac20" & group=="top",
    .(measure,genes,high_sites,low_sites,gap,lo,hi)]
same[, sites := high_sites + low_sites]
stopifnot(nrow(same)==3L,uniqueN(same$genes)==1L,uniqueN(same$sites)==1L,
          abs(same[measure=="EM",gap]-same[measure=="evoC",gap]-
              same[measure=="EM_minus_evoC",gap])<1e-10)
print(same)
write_precise(same,file.path(out,"brief_assays.tsv"))
print(chemistry[,.(mark,low,high,gap,genes)])
print(groups)
print(fifths[fifth==5L,.(mean,pool_lo,pool_hi)])

# 38u4.3  Keep the two denominators and types of interval separate ----------
top <- groups[top==TRUE]
other <- groups[top==FALSE]
names <- c(sprintf("Within top genes\n%s bins per tail",format(top$tail_bins,big.mark=",")),
           sprintf("Between genes\n%d genes per fifth",top$genes))
style <- theme_minimal(base_size=11) +
    theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
          axis.title.y=element_blank(),legend.position="bottom",legend.title=element_blank(),
          plot.title=element_text(face="bold",colour=ink,size=12),
          plot.subtitle=element_text(size=10,margin=margin(b=8)),
          plot.margin=margin(8,10,8,10))
panel_a <- ggplot() +
    geom_segment(data=levels,aes(x=ctrl,xend=mut,y=y,yend=y),linewidth=.65,colour="#556D80") +
    geom_point(data=individuals,aes(gap,y,colour=genotype),shape=1,size=2,show.legend=FALSE) +
    geom_point(data=means,aes(gap,y,colour=genotype),size=3.5) +
    geom_text(data=means,aes(text_x,y,label=sprintf("%.2f",gap),colour=genotype,hjust=as.integer(left)),
              fontface="bold",size=3.5,show.legend=FALSE) +
    geom_text(data=levels,aes(x=23,y=y,label=sprintf("%+.2f",delta)),fontface="bold",colour=ink,size=4) +
    annotate("text",x=23,y=2.58,label="Change",fontface="bold",colour=ink,size=3.5) +
    scale_colour_manual(values=c(ctrl=blue,mut=pink),breaks=c("ctrl","mut"),labels=c("Control","Mutant")) +
    scale_x_continuous(breaks=seq(0,20,5),limits=c(0,24.5)) +
    scale_y_continuous(limits=c(.57,2.68),breaks=1:2,labels=names) +
    labs(title="A    Adult 5hmCG at two scales",x="5hmCG gap (percentage points)",
         subtitle="Higher minus lower normal P20 H3K27ac. Large dots show means and open circles show pools.") + style
same[, y := match(measure,c("EM_minus_evoC","evoC","EM"))]
panel_b <- ggplot(same,aes(gap,y)) +
    geom_vline(xintercept=0,colour="#91AAB6") +
    geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=.16,colour="#087962",linewidth=.7) +
    geom_point(size=3.2,colour="#087962") +
    geom_text(aes(x=hi+.3,label=sprintf("%+.2f",gap)),hjust=0,size=3.4,colour="#087962",fontface="bold") +
    scale_y_continuous(breaks=1:3,labels=c("EM minus evoC","evoC","EM"),limits=c(.6,3.4)) +
    scale_x_continuous(breaks=seq(-2,8,2),limits=c(-3,10.3)) +
    labs(title="B    Total modified CG on the same CpGs",
         subtitle=sprintf("%d shared sites in %d top genes. Whiskers give 95%% chromosome intervals.",same$sites[1],same$genes[1]),
         x="Change in the high-minus-low gap (percentage points)") + style
k <- fifths[fifth==5L]
caption <- sprintf(paste0("A    The local 5hmCG gap widened in %d/%d genes by point estimate, ",
                "and in %d/%d in both adult batches.\n",
                "      The mean change was %+.2f points [%.2f, %.2f across pools], ",
                "versus %+.3f in the other %s genes.\n",
                "B    The two assays use the same adult DNA pools and measure total modification here."),
        top$positive,top$genes,top$both_pos,top$genes,k$mean,k$pool_lo,k$pool_hi,
        other$gap,format(other$genes,big.mark=","))
page <- panel_a / panel_b + plot_annotation(
    title="The local 5hmCG gap widens as more CG becomes modified",
    subtitle="The top group was identified after examining the five activity groups.",
    caption=caption,theme=theme(plot.title=element_text(face="bold",colour=ink,size=16),
        plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9.5,lineheight=1.35),
        plot.background=element_rect(fill="white",colour=NA),plot.margin=margin(15,18,15,18)))
ggsave(figure,page,width=9,height=8.4,device=grDevices::cairo_pdf)
cat("Saved",figure,"and the paired summary in",out,"\n")
