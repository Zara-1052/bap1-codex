# 29_parmar_method/section_29pm16_scale_figure.R
# When would increased regions outnumber decreased regions?
# Unit    the number of discoveries among all peaks or transcripts on one assumed global scale
# Inputs  29pm10–11 and the separately qualified 28v date comparison
# Outputs additional conditional fits, plot tables and figures/scale_calls.pdf
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm16_scale_figure.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
library(ggplot2)
source("29_parmar_method/adult_comparisons.R")
dest <- file.path(out,"fits")
figures <- "29_parmar_method/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
grid <- fread(file.path(dest,"global_ratio_sweep.tsv"))
crossing <- fread(file.path(dest,"crossings.tsv"))
design <- readRDS(file.path(dest,"adult_design.rds"))
spike <- fread("28_spike/tables/expansion/contrasts.tsv")[mark=="H2AK119ub" & unit=="date"]
stopifnot(nrow(spike)==1L)
panels <- c(me3late="Late H3K27me3 peaks",pcgenes="Protein-coding transcript spans")
colors <- c(Decrease="#006B74",Increase="#BD4F17")

# 29pm16.1  Test the illustrative value quoted between grid points ----
# The four-date E. coli estimate is imprecise. Here it supplies
# a possible scenario, with both interval endpoints, without
# attributing per-nucleus calibration to the material.
examples <- c(printed=.225,observed=spike$mean,lower=spike$lo,upper=spike$hi)
cases <- list()
for (panel in names(panels)) {
  equal <- readRDS(file.path(dest,paste0(panel,".rds")))$inputs[["depth (equal track total)"]]
  for (name in names(examples)) {
    x <- equal
    x[,design[,"mut"]==1] <- x[,design[,"mut"]==1]*2^examples[[name]]
    fitted <- adult_effect(x,design)
    summary <- call_summary(fitted,x,panel,name)
    summary[,log2_shift:=examples[[name]]]
    cases[[paste(panel,name)]] <- summary
  }
}
conditional <- rbindlist(cases)
print(conditional[,.(regions,scale,log2_shift,down_adjP05,up_adjP05,median_FC_ratio_of_means)])
write_precise(conditional,file.path(dest,"conditional.tsv"))

# 29pm16.2  Contrast fitted counts at each assumed total ----
# Each point is a separate model with its own BH adjustment.
# Shade the two adjacent tested ratios where call balance reverses.
# At zero the libraries have equal readable totals by construction.
lines <- melt(grid,id.vars=c("regions","c_log2_mut_total_vs_depth"),measure.vars=c("down_adjP05","up_adjP05"),
              variable.name="direction",value.name="calls")
lines[,direction:=fifelse(direction=="down_adjP05","Decrease","Increase")]
lines[,panel:=panels[regions]]
crossing[,panel:=panels[regions]]
crossing[,interval:=sprintf("%.2f to %.2f",last_more_down,first_more_up)]
write_precise(lines,file.path(dest,"plot_calls.tsv"))
write_precise(crossing,file.path(dest,"plot_intervals.tsv"))
chart <- ggplot(lines,aes(c_log2_mut_total_vs_depth,calls,color=direction))+
   geom_rect(data=crossing,aes(xmin=last_more_down,xmax=first_more_up,ymin=-Inf,ymax=Inf),
             fill="#E8E5D7",inherit.aes=FALSE)+
   geom_vline(xintercept=0,linewidth=.45,color="grey40",linetype=2)+
   geom_line(linewidth=.9)+geom_point(size=1.65)+
   geom_text(data=crossing,aes(x=(last_more_down+first_more_up)/2,y=14000,label=interval),
             inherit.aes=FALSE,size=3.3,color="#474334")+
   facet_wrap(~panel,nrow=1)+
   scale_color_manual(values=colors,name=NULL)+
   scale_x_continuous(breaks=seq(-.4,.6,.2))+
   scale_y_continuous(labels=scales::label_comma(),breaks=seq(0,15000,3000),
                      expand=expansion(mult=c(.025,.065)))+
   labs(title="H2AK119ub call balance depends on the assumed mutant total",
        subtitle="Six adult animals per genotype. The dashed line marks equal totals. Shading brackets the change in majority.",
        x="Assumed mutant total relative to equal totals (log2)",
        y="Regions with BH-adjusted P < 0.05",
        caption="Direction uses the ratio of group means. All fits use the same animals.")+
   theme_minimal(base_size=11)+
   theme(legend.position="top",legend.justification="left",panel.grid.minor=element_blank(),
     strip.text=element_text(face="bold"),plot.title=element_text(face="bold"),
     plot.caption=element_text(hjust=0,color="grey35"),panel.spacing=grid::unit(1.5,"lines"))
print(head(lines))
ggsave(file.path(figures,"scale_calls.pdf"),chart,width=10.5,height=5.3,device=cairo_pdf)
ggsave(file.path(figures,"scale_calls.png"),chart,width=10.5,height=5.3,dpi=150,bg="white")
cat("Saved plot tables in",dest,"and both renderings in",figures,"\n")
