# 65_gst_genes/section_65gg22_denominator_figure.R
# Which apparent GST associations change when the reference group changes?
# Unit    An overlap count, a conditional odds ratio, or a rank correlation.
# Inputs  65gg01, 02, 06 and 09 saved tables.
# Outputs 65_gst_genes/figures/denominator_corrections.pdf and denominator_*.tsv.
# From research/R in cleave run
# Rscript 65_gst_genes/section_65gg22_denominator_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("65_gst_genes/gene_inputs.R")
folder <- "65_gst_genes/figures"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
categories <- query_genes("overlap_categories.tsv")
odds <- query_genes("overlap_odds.tsv")
joint <- query_genes("coordinated_GST_enrichment_revisions.tsv")
ratios <- query_genes("ratio_model_revisions.tsv")
groups <- c("hyper","hypo","below_threshold")
status <- c("up_only","down_only","both")
queries <- c("any_up","any_down","up_only_given_unambiguous")
versions <- c(historical="legacy_q_dedup_inclusive",restored="interval_records_autosomal_gtf")
comma <- function(n) format(n,big.mark=",",trim=TRUE,scientific=FALSE)

# 1. Keep the 5mCG population fixed across the three plotted outcomes.
# Each annotation contributes to one bar or to the unplotted remainder.
bars <- function(version) {
  d <- categories[categories$population==versions[[version]],]
  d <- d[match(groups,d$methylation),]
  caption <- paste0(c("Higher 5mCG","Lower 5mCG","5mCG q ≥ 0.05"),"\n(",comma(d$N),")")
  do.call(rbind,lapply(seq_along(status),function(i) {
    value <- d[[status[i]]]
    data.frame(version,d[c("methylation","N","neither")],label=caption,category=status[i],
         n=value,pct=100*value/d$N,position=seq_len(nrow(d))+(i-2)*.24)
  }))
}
pop <- do.call(rbind,lapply(names(versions),bars))
pop$category <- factor(pop$category,status,labels=c("Gain only","Loss only","Both"))
print(pop)
write_precise(pop,file.path(folder,"denominator_rates.tsv"))

# 2. The third odds ratio conditions on having exactly one direction.
# All interval endpoints are on the odds scale. Log10 is used for display.
overlap <- do.call(rbind,lapply(names(versions),function(version) {
  d <- odds[odds$population==versions[[version]],]
  x <- d[match(queries,d$estimand),]
  data.frame(version,label=c("Any gain","Any loss","Gain only vs loss only"),
             x[c("estimand","conditional_OR","ordinary_CI_low","ordinary_CI_high")])
}))
joint$label <- paste0(c("Selected export","Exported tests only","Assigned, nearest",
   "Assigned, any gain","Unique loci, nearest","Unique loci, any gain")," (",comma(joint$n),")")
change <- ratios[match(c("legacy_ratio_finite","canonical_only","reverse_only"),ratios$population),]
change$label <- paste0(c("Pooled","5mCG ↑, 5hmCG ↓","5mCG ↓, 5hmCG ↑"),"\n(",comma(change$n),")")
write_precise(overlap,file.path(folder,"denominator_overlap.tsv"))
write_precise(joint,file.path(folder,"denominator_joint.tsv"))
write_precise(change,file.path(folder,"denominator_ratio.tsv"))

# 3. Recover the historical audit comparison on page one. Page two
# uses restored autosomal coordinates for the overlap and also includes
# the two unique-symbol joint estimates. The change-ratio calculation
# retains the original 12,149 observations in both displays.
common <- theme_minimal(base_size=10.5)+theme(panel.grid.minor=element_blank(),
      plot.title=element_text(face="bold",size=12),panel.grid.major.y=element_blank(),
      plot.caption=element_text(hjust=0,size=9),legend.position="bottom",
      plot.margin=margin(10,12,8,10),axis.text=element_text(colour="#183748"))
colours <- c("#BE5734","#43749A","#846293")
rate_plot <- function(d) {
  first <- d[1:3,]
  ggplot(d,aes(position,pct,fill=category))+
    geom_col(width=.22)+geom_text(aes(label=n),vjust=-.4,size=3)+
    scale_fill_manual(values=colours)+
    scale_x_continuous(breaks=1:3,labels=first$label)+
    scale_y_continuous(limits=c(0,9.6),breaks=c(0,2,4,6,8))+
    labs(title="A   GST peaks overlapping tested genes",x=NULL,y="Percent of all gene records",fill=NULL,
       caption=paste("Neither direction in",paste(comma(first$neither),collapse=" / "),"records."))+
    common+theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour="#E6EBED"))
}
odds_plot <- function(d,title,xlab,limits,ticks,highlight=FALSE) {
  d$label <- factor(d$label,levels=rev(d$label))
  d$emphasis <- ifelse(highlight & seq_len(nrow(d))==1,"historical","ordinary")
  ggplot(d,aes(OR,label))+
    geom_vline(xintercept=1,colour="#ABB7BE",linetype=2)+
    geom_errorbar(aes(xmin=CI_low,xmax=CI_high),width=.16,orientation="y",colour="#344D64")+
    geom_point(aes(colour=emphasis),size=2.9)+
    scale_x_log10(limits=limits,breaks=ticks)+
    scale_colour_manual(values=c(historical="#B04B3F",ordinary="#344D64"),guide="none")+
    labs(title=title,x=xlab,y=NULL,caption="Dots show conditional odds ratios with 95% Fisher intervals.")+common
}
ratio_plot <- ggplot(change,aes(factor(label,levels=label),rho_ratio))+
  geom_hline(yintercept=0,colour="#95AAB3")+
  geom_col(fill=c("#80929C",colours[1:2]),width=.65)+
  geom_text(aes(label=sprintf("%+.3f",rho_ratio),vjust=ifelse(rho_ratio>0,-.5,1.35)),size=3.3)+
  scale_y_continuous(limits=c(-.25,.19),breaks=c(-.2,-.1,0,.1))+
  labs(title="D   Change ratio and mean assigned GST Fold",x=NULL,y="Spearman correlation",
       caption="A positive ratio permits either opposite-sign pairing.")+
  common+theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour="#E6EBED"))
path <- file.path(folder,"denominator_corrections.pdf")
cairo_pdf(path,width=12,height=8.3)
for (version in names(versions)) {
  first <- rate_plot(pop[pop$version==version,])
  b <- overlap[overlap$version==version,]
  second <- odds_plot(data.frame(label=b$label,OR=b$conditional_OR,CI_low=b$ordinary_CI_low,
          CI_high=b$ordinary_CI_high),"B   GST overlap odds by 5mCG direction",
          "Higher versus lower 5mCG",c(.15,14),c(.2,.5,1,2,5,10))
  shown <- if (version=="historical") joint[1:4,] else joint
  third <- odds_plot(shown,"C   Joint measurement eligibility",
          "Coordinated DNA and GST gain",c(.5,10),c(.5,1,2,5,10),TRUE)
  subtitle <- if (version=="historical") "Reported overlap at the first minimum-q gene per symbol." else
    "Restored autosomal gene boundaries for A and B. The last two rows of C require a unique DNA interval."
  display <- ((first | second) / (third | ratio_plot))+
      plot_annotation(title="How the denominator changes the GST comparison",subtitle=subtitle,
                      theme=theme(plot.title=element_text(face="bold",size=16)))
  print(display)
}
dev.off()
cat("Saved both comparison figures in",path,"and their four input tables\n")
