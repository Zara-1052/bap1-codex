# 29_chromhmm/section_29ch18_panel_figure.R
# Which changes survive both a scale choice and the matrix versions?
# Unit    one panel-level log2 mutant/control effect or a 10 bp profile across stored matrix rows
# Inputs  29ch02 matrix profiles and 29ch12 readable track comparisons
# Outputs tables/display figure inputs and figures/state_comparisons.pdf
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch18_panel_figure.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
library(ggplot2)
library(patchwork)
figures <- file.path("29_chromhmm","figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
dest <- file.path(out,"display")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
measured <- fread(file.path(out,"tracks/state_genotype_scale.tsv"))
labels <- fread(file.path(out,"matrix_libraries.tsv"))
stages <- c(Earlier="matrix_addison_h2ak119ub_state3_bivalent.gz",
            Later="matrix_Bullarda__h2ak119ub_state3_bivalent.gz")
panel_names <- c("1I"="1I   H2AK119ub at enhancers", "1L"="1L   H2AK119ub at bivalent sites",
       "2C"="2C   H3K27ac at enhancers","4E"="4E   H3K27me3 at enhancers",
       "4F"="4F   H3K27me3 at promoters","4J"="4J   H3K27ac at bivalent sites")
colors <- c("Lab scale"="#745B98","Equal readable total"="#067168")
groups <- c(Control="#3C599A",Mutant="#B45510")

# 29ch18.1  Restrict the scale comparison to the six cited combinations ----
# The lab and depth effects both use the same thirty registered
# tracks, with autosomal readability applied before summing. The
# six panels share measurements across neighboring state windows.
six <- measured[panel %in% names(panel_names) & region=="deeptools_windows"]
six[,description:=unname(panel_names[panel])]
six[,changed_sign:=sign(lab_pooled)!=sign(depth_pooled)]
print(six[,.(panel,mark,lab_pooled,depth_pooled,changed_sign)])
points <- melt(six,id.vars=c("panel","description"),measure.vars=c("lab_pooled","depth_pooled"),
             variable.name="definition",value.name="estimate")
points[,scale:=fifelse(definition=="lab_pooled","Lab scale","Equal readable total")]
write_precise(points,file.path(dest,"plot_scale_points.tsv"))

# 29ch18.2  Contrast both stored bivalent H2AK119ub matrices directly ----
# These profiles include all rows in the actual files. No correction
# is applied to the measurements in the heatmaps. Their observed
# group labels alone define each curve.
profiles <- list()
for (stamp in names(stages)) {
  file <- stages[[stamp]]
  input <- readRDS(file.path(out,"heatmaps",sub("[.]gz$",".rds",file)))
  meta <- labels[matrix==file][order(position)]
  stopifnot(identical(meta$label,colnames(input$profile)))
  n <- sum(meta$genotype=="ctrl")
  date_label <- if (stamp=="Earlier") "January 8" else "January 12"
  title <- sprintf("%s  ·  %d per group",date_label,n)
  profiles[[stamp]] <- data.table(date=title,distance=seq(-4995L,4995L,by=10L),
       Control=rowMeans(input$profile[,meta$genotype=="ctrl",drop=FALSE]),
       Mutant=rowMeans(input$profile[,meta$genotype=="mut",drop=FALSE]))
}
profile <- melt(rbindlist(profiles,idcol="version"),id.vars=c("version","date","distance"),
        variable.name="genotype",value.name="signal")
write_precise(profile,file.path(dest,"plot_matrix_profiles.tsv"))
print(profile[,.(mean=mean(signal),maximum=max(signal)),by=.(version,genotype)])

# 29ch18.3  Keep the horizontal and vertical units visible ----
# The horizontal pair uses the two normalizers. The profiles on
# the right compare different underlying matrices at their own
# plotted scale. Neither source measures per-nucleus abundance.
panel_order <- rev(panel_names)
six[,description:=factor(description,levels=panel_order)]
points[,description:=factor(description,levels=panel_order)]
a <- ggplot(points,aes(x=estimate,y=description))+
  geom_vline(xintercept=0,color="#53585D",linetype=2,linewidth=.5)+
  geom_segment(data=six,aes(x=lab_pooled,xend=depth_pooled,y=description,yend=description),
       color="#BCBFC2",linewidth=1,inherit.aes=FALSE)+
  geom_point(aes(color=scale,shape=scale),size=3.5)+
  scale_color_manual(values=colors,name=NULL)+
  scale_shape_manual(values=c("Lab scale"=16,"Equal readable total"=17),name=NULL)+
  scale_x_continuous(breaks=seq(-.4,1.2,.2))+
  labs(title="Registered tracks at six state panels",x="Log2 mutant / control over ±5 kb",y=NULL)+
  theme_minimal(base_size=11)+
  theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),legend.position="top",
        plot.title=element_text(face="bold",size=12),axis.text.y=element_text(color="#1F2A30"))
profile[,date:=factor(date,levels=unique(date))]
b <- ggplot(profile,aes(distance/1000,signal,color=genotype))+
  geom_vline(xintercept=0,linetype=3,color="grey50")+
  geom_line(linewidth=.75)+facet_wrap(~date,ncol=1)+
  scale_color_manual(values=groups,name=NULL)+
  scale_x_continuous(breaks=c(-5,-2.5,0,2.5,5))+
  labs(title="Bivalent H2AK119ub in stored matrices",x="Distance from segment center (kb)",
       y="Mean plotted signal")+
  theme_minimal(base_size=11)+theme(legend.position="top",plot.title=element_text(face="bold",size=12),
       panel.grid.minor=element_blank(),strip.text=element_text(size=9))
plot <- a+b+plot_layout(widths=c(1,.95))+
  plot_annotation(title="The direction at bivalent sites depends on the denominator",
       subtitle="H2AK119ub changes from a decrease to a small increase under equal readable totals.",
       caption="The two heatmap versions differ in coverage under shared sample labels. The earlier matrix cannot inherit the later depth estimate.",
       theme=theme(plot.title=element_text(size=16,face="bold"),
                   plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,color="grey30",size=9)))
ggsave(file.path(figures,"state_comparisons.pdf"),plot,width=12.5,height=5.9,device=cairo_pdf)
ggsave(file.path(figures,"state_comparisons.png"),plot,width=12.5,height=5.9,dpi=145,bg="white")
cat("Saved both plot tables in",dest,"and the figure in",figures,"\n")
