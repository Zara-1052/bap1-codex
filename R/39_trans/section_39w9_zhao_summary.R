# 39_trans/section_39w9_zhao_summary.R
# How much can these twelve libraries say about genotype and developmental differences?
# Unit  a mouse, a Welch comparison, or a hypothetical change in trans fraction
# Inputs  39w3 library scores, 39w4 omission contrasts and 39w8 scenario estimates
# Outputs  39_trans/figures/zhao.pdf and tables/zhao/{mouse_points,displayed_effects,
#          scenario_plot}.tsv
# Working directory  research/R. Rscript 39_trans/section_39w9_zhao_summary.R

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
out <- "39_trans/tables/zhao"
figure <- "39_trans/figures/zhao.pdf"
libraries <- fread(file.path(out,"library_values.tsv"))
effects <- fread(file.path(out,"contrasts.tsv"))
scenarios <- fread(file.path(out,"scenario_interactions.tsv"))
colours <- c(ctrl="#29596b",mut="#b55126")

# 39w9.1  Compare individual libraries before plotting a model interval
# The three adult controls separate from the three P13 controls in
# both preference and the fraction of all contacts used in the test.
points <- libraries[,.(library,age,genotype,percent=100*tf_masked_over_total,
                 preference=bal_enh_pref,chrY_per_million,replicate=sub(".*_","",library))]
print(points[,.(n=.N,min=min(preference),max=max(preference)),by=.(age,genotype)])
write_precise(points,file.path(out,"mouse_points.tsv"))
cloud <- ggplot(points,aes(percent,preference,colour=genotype)) +
    geom_point(size=2.5)+ggrepel::geom_text_repel(aes(label=replicate),size=3,seed=31,
             box.padding=.25,point.padding=.3,show.legend=FALSE,max.overlaps=Inf,min.segment.length=0) +
    facet_wrap(~age,nrow=1,scales="free_x") +
    scale_colour_manual(values=colours,labels=c("Control","Mutant")) +
    scale_y_continuous(expand=expansion(mult=c(.08,.20))) +
    scale_x_continuous(expand=expansion(mult=.15)) +
    labs(title="A   Individual libraries",x="Masked trans contacts / all contacts (%)",
          y="Balanced enhancer preference",colour=NULL)+
    theme_bw(base_size=10)+theme(legend.position="bottom",panel.grid.minor=element_blank())

# 39w9.2  Preserve the original raw-count P13 interval crossing zero
shown <- effects[mask=="merged" & panel=="enhxenh" & metric=="preference" &
               contrast %in% c("P13 mut vs ctrl","adult mut vs ctrl","interaction")]
shown[,term := factor(contrast,levels=c("interaction","adult mut vs ctrl","P13 mut vs ctrl"),
                   labels=c("Interaction","Adult","P13"))]
write_precise(shown,file.path(out,"displayed_effects.tsv"))
intervals <- ggplot(shown,aes(pct,term,colour=kind))+
    geom_vline(xintercept=0,colour="#707070",linetype=2)+
    geom_errorbar(aes(xmin=pct_lo,xmax=pct_hi),position=position_dodge(width=.45),
                  orientation="y",width=.12)+
    geom_point(position=position_dodge(width=.45),size=2.3)+
    scale_colour_manual(values=c(bal="#29596b",raw="#9357a1"),labels=c("Balanced","Raw"))+
    labs(title="B   Mutant vs control",x="Relative difference (%) with 95% interval",
         y=NULL,colour=NULL)+theme_bw(base_size=10)+theme(legend.position="bottom")
# 39w9.3  Compare one assumed contamination rate to a range of alternatives
titles <- c(observed="Observed",share="Displacement",odds="Added random contacts",
            calib_P13_slope="P13 slope",calib_adult_slope="Adult slope")
rows <- scenarios[panel=="bal_enh_pref"]
display <- rbind(rows[,.(tf,scenario,group="ctrl",estimate=ctrl_dev_pct,low=ctrl_lo,high=ctrl_hi)],
                 rows[,.(tf,scenario,group="mut",estimate=mut_dev_pct,low=mut_lo,high=mut_hi)])
display[,model := factor(scenario,levels=rev(names(titles)),labels=rev(titles))]
display[,fraction := fifelse(tf=="tf_masked_over_total","Masked trans / entire library",
                           "All autosomal trans / autosomal contacts")]
write_precise(display,file.path(out,"scenario_plot.tsv"))
changes <- ggplot(display,aes(estimate,model,colour=group))+
    geom_vline(xintercept=0,colour="grey60",linetype=2)+
    geom_errorbar(aes(xmin=low,xmax=high),position=position_dodge(width=.48),
                  orientation="y",width=.12)+
    geom_point(position=position_dodge(width=.48),size=2.2)+
    facet_wrap(~fraction,nrow=1)+scale_colour_manual(values=colours,labels=c("Control","Mutant"))+
    labs(title="C   Adult vs P13 under alternative assumptions about random ligation",
         x="Change in enhancer preference (%) with 95% interval",y=NULL,colour=NULL)+
    theme_bw(base_size=10)+theme(legend.position="bottom")
page <- (cloud | intervals) / changes +
    plot_annotation(title="Contacts among enhancer-dense regions on different chromosomes",
               subtitle="The age groups differ in batch, trans fraction and sex inferred from X and Y coverage.",
               caption="Three animals per genotype and age. The scenario intervals hold the assumed adjustment fixed.")
ggsave(figure,page,width=11.6,height=8.4,device=grDevices::cairo_pdf)
cat("Saved",figure,"and all three plotting tables in",out,"\n")
