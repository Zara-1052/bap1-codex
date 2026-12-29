# 66_noncg/section_66u2_GST_figures.R
# How do the peak, sequence and local-accessibility comparisons fit together?
# Unit  a GST peak, a library or a model comparison, labeled per panel
# Inputs  66u1 plot objects. This section needs no raw tracks.
# Outputs  66_noncg/figures/{readout,motif,spatial}.pdf
# Working directory  research/R. Rscript 66_noncg/section_66u2_GST_figures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
folder <- "66_noncg/tables"
out <- "66_noncg/figures"
dir.create(out,showWarnings = FALSE)
readout <- readRDS(file.path(folder,"plot_readout.rds"))
motif <- readRDS(file.path(folder,"plot_motif.rds"))
spatial <- readRDS(file.path(folder,"plot_spatial.rds"))
ink <- "#102b3a"
colors <- c(ctrl = "#2e607e",mut = "#b64138")
methods <- c(emseq = "#00766d",wgbs = "#754778")
style <- theme_minimal(base_size = 11.5) +
     theme(panel.grid.minor = element_blank(),panel.grid.major.x = element_blank(),
       axis.title = element_text(color = ink),legend.position = "bottom",legend.title = element_blank(),
       panel.spacing = grid::unit(10,"pt"),plot.title = element_text(face = "bold",color = ink,size = 13),
       plot.subtitle = element_text(color = "#476173",size = 10),
       plot.margin = margin(10,15,10,12),legend.margin = margin(0,0,0,0))
page <- theme(plot.title = element_text(face = "bold",size = 18,color = ink),
         plot.subtitle = element_text(size = 12,color = "#476173",margin = margin(b = 10)),
         plot.caption = element_text(hjust = 0,color = "#476173",size = 10),plot.margin = margin(12,16,12,16))
ages <- c("P12\n2 per group","P13\n5 per group","Adult\n7 per group")

# 66u2.1  Start with the full empirical distribution of measured peaks
# Points outside the original viewing range remain in the denominator.
curves <- readout$curves
levels <- c("down","invariant","up")
counts <- curves[,.N,by = group][match(levels,group),N]
labels <- paste(c("GST loss","Below threshold","GST gain"),format(counts,big.mark = ",",trim = TRUE))
a <- ggplot(curves,aes(CAC_delta,fraction,color = group)) +
     geom_vline(xintercept = 0,color = ink,linewidth = .35) + geom_line(linewidth = 1.1) +
     scale_color_manual(values = c(down = "#b64138",invariant = "#8094a0",up = "#00766d"),
               breaks = levels,labels = labels) +
     coord_cartesian(xlim = c(-19,36),ylim = c(-.01,1.02),expand = FALSE) +
     scale_y_continuous(labels = scales::label_percent()) +
     labs(title = "A    Changes in GST windows",subtitle = "Shared CAC sites in the two group-average EM-seq tracks",
         x = "Modified CAC change (percentage points)",y = "Cumulative share of windows") + style
pilot <- readout$pilot
means <- unique(pilot[,.(method,x,delta_pp)])
b <- ggplot(pilot,aes(dot,pp,color = method)) + geom_hline(yintercept = 0,linewidth = .35,color = ink) +
     geom_point(size = 2.6,alpha = .82) +
     geom_segment(data = means,aes(x = x-.105,xend = x+.105,y = delta_pp,yend = delta_pp,color = method),
               inherit.aes = FALSE,linewidth = .9) +
     scale_x_continuous(breaks = 0:4,labels = c("Loss","Below\nthreshold","Gain","Gain, no\n5mCG rise","Gain, no\nCpG motif")) +
     scale_color_manual(values = methods,labels = c("EM-seq","WGBS")) +
     coord_cartesian(ylim = c(-11,22)) +
     labs(title = "B    Shared positions in four pilot mice",subtitle = "Each point compares one mutant and one control",
          x = NULL,y = "Modified CAC change (points)") + style
models <- readout$models
models[,index := match(model,c("new_CH","new_CAC","new","old")) + ifelse(subgroup == "clean",.17,-.17)]
c <- ggplot(models,aes(R2,index,fill = subgroup)) + geom_col(orientation = "y",width = .31) +
     geom_text(aes(label = sprintf("%.3f",R2)),nudge_x = .012,hjust = 0,size = 3.2) +
     scale_y_continuous(breaks = 1:4,labels = c("Add CH changes","Add CAC change","Updated model","Lab CG + marks")) +
     scale_fill_manual(values = c(clean = "#2e607e",below_threshold = "#986600"),breaks = c("clean","below_threshold"),
               labels = c("All eligible (196,641)","Below threshold (187,997)")) +
     coord_cartesian(xlim = c(0,.7)) + labs(title = "C    GST prediction",subtitle = "Refit on peaks below threshold separately",
          x = "Held-out R²",y = NULL) + style + theme(panel.grid.major.y = element_blank())
# In these panels a diamond identifies the first adult preparation.
# A horizontal segment is the arithmetic mean of the library log ratios.
library_points <- function(d,labels,limits,connect = FALSE) {
    centers <- unique(d[,.(center,mean,condition)])
    p <- ggplot(d,aes(dot,log2ratio,color = condition)) + geom_hline(yintercept = 0,linewidth = .35,color = ink)
    if (connect) p <- p + geom_line(aes(group = track),alpha = .35,linewidth = .45)
    p + geom_segment(data = centers,aes(x = center-.115,xend = center+.115,y = mean,yend = mean,color = condition),
              inherit.aes = FALSE,linewidth = .9) +
        geom_point(aes(shape = shape),size = 2.65) +
        scale_x_continuous(breaks = seq_along(labels)-1L,labels = labels) +
        scale_shape_manual(values = c(circle = 16,diamond = 18),guide = "none") +
        scale_color_manual(values = colors,labels = c("Control","Mutant")) +
        coord_cartesian(xlim = c(-.5,length(labels)-.5),ylim = limits) + style
}
d <- library_points(readout$tiles,ages,c(-.42,.84)) +
   labs(title = "D    Developmental stage",subtitle = "10 kb tiles ranked by pilot EM-seq CAC change",
        x = NULL,y = "GST log₂(high / low decile)")
figure <- ((a | b) / (c | d)) + plot_annotation(title = "Modified CAC changes track the adult MeCP2–GST signal",
       subtitle = "A positive difference indicates higher signal in the Bap1 mutant. Both pilot chemistries use the same mice.",
       caption = "GST denotes recombinant MeCP2–GST CUT&RUN. Horizontal ticks show means. Diamonds identify the first adult preparation.",
       theme = page)
ggsave(file.path(out,"readout.pdf"),figure,width = 13,height = 9.2,device = cairo_pdf)

# 66u2.2  Compare the same local motif exchange across assays and masks
# Each dot now estimates a model coefficient. Intervals refer to libraries.
intervals <- function(d,labels,colors,limits = NULL) {
    x <- copy(d)
    x[,i := rev(seq_len(.N))]
    ggplot(x,aes(diff_log2ratio,i)) + geom_vline(xintercept = 0,linewidth = .35,color = ink) +
       geom_segment(aes(x = ci95_low,xend = ci95_high,yend = i),color = colors,linewidth = .9) +
       geom_point(color = colors,size = 3) +
       scale_y_continuous(breaks = x$i,labels = labels) +
       coord_cartesian(xlim = limits) + labs(x = "Mutant − control (log₂ ratio contrast)",y = NULL) +
       style + theme(panel.grid.major.x = element_line(color = "#e4eaee"),panel.grid.major.y = element_blank())
}
a <- library_points(motif$points,c("Low CA change\n15,802 pairs","High CA change\n16,119 pairs"),c(-.09,.395),TRUE) +
     labs(title = "A    A local comparison in adult libraries",subtitle = "The selector excludes CAC. One pair per 10 kb tile.",
          x = NULL,y = "GST log₂(CAC-rich / CTC-rich)")
b <- intervals(motif$specificity,c("P12 GST","P13 GST","Adult GST","Adult H2AK119ub","Adult H3K27ac","Adult ATAC"),
                  c("#8094a0","#8094a0","#00766d",rep("#2e607e",3L)),c(-.15,.2)) +
     labs(title = "B    Specificity across assays",subtitle = "High versus low CA change with 95% intervals")
c <- intervals(motif$variants,c("All pairs","Exact GC match","No local CG","No repeats","No GST peak","WGBS selector"),
                 c("#00766d",rep("#2e607e",4L),"#754778"),c(-.015,.31)) +
     labs(title = "C    Selection and sequence checks",subtitle = "Adult GST at the indicated subset of matched pairs")
d <- intervals(motif$fragments,c("All lengths","<100 bp","100–179 bp","180–500 bp"),
                 c("#00766d",rep("#2e607e",3L))) +
     labs(title = "D    Paired fragment counts",subtitle = "MAPQ ≥30 on the positive-TLEN end, endpoint duplicates collapsed")
figure <- ((a | b) / (c | d)) + plot_annotation(title = "GST redistribution favors CAC-rich sequence within a 10 kb region",
       subtitle = "Matched 200 bp segments have equal CpG and CAC + CTC counts. GC content differs by at most two percentage points.",
       caption = "Paired points show the same adult GST library. Other panels estimate how genotype changes the high-versus-low contrast.",
       theme = page)
ggsave(file.path(out,"motif.pdf"),figure,width = 13,height = 9,device = cairo_pdf)

# 66u2.3  Focus on accessibility losses and compare the different controls
x <- spatial$chemistry
x[,index := match(mark,c("5mCG","5hmCG","Modified CAC")) + ifelse(zone == "core",-.17,.17)]
a <- ggplot(x,aes(index,value,fill = zone)) + geom_col(width = .32) + geom_hline(yintercept = 0,color = ink,linewidth = .35) +
      geom_text(aes(label = sprintf("%+.2f",value)),vjust = ifelse(x$value>=0,-.35,1.35),size = 3.3) +
      scale_fill_manual(values = c(core = "#754778",flank = "#00766d"),labels = c("Center","Flanks")) +
      scale_x_continuous(breaks = 1:3,labels = c("5mCG","5hmCG","Modified CAC")) +
      coord_cartesian(ylim = c(-3.7,8.6)) +
      labs(title = "A    DNA modification",subtitle = "One center lacks measured CAC. Other means use all 3,782 peaks.",
           x = NULL,y = "Mutant − control (points)") + style
b <- library_points(spatial$signals,ages,c(-.12,1.83)) +
     labs(title = "B    GST signal per library",subtitle = "A multiplicative scaling factor cancels within each ratio.",
          x = NULL,y = "GST log₂(center / flank)")
x <- spatial$forecasts
x[,i := rev(seq_len(.N))]
c <- ggplot(x,aes(predicted,i)) + geom_col(width = .58,orientation = "y",
                       fill = c("#8094a0","#8094a0","#2e607e","#00766d","#2e607e")) +
     geom_vline(xintercept = x$observed[1],linetype = 2,linewidth = .7,color = colors["mut"]) +
     geom_text(aes(label = sprintf("%.3f",predicted)),nudge_x = .012,hjust = 0,color = "white",size = 3.2,fontface = "bold") +
     scale_y_continuous(breaks = x$i,labels = c("Monotone","Two densities","DNA + region","Add ATAC","Add ATAC + marks")) +
     coord_cartesian(xlim = c(-.71,0)) +
     labs(title = "C    Predicting GST at closing sites",subtitle = sprintf("Training on other sites. Dashed line shows observed %.3f.",x$observed[1]),
         x = "Change in GST log₂(center / flank)",y = NULL) + style + theme(panel.grid.major.y = element_blank())
d <- intervals(spatial$balanced,c("Unweighted","Two densities","More DNA terms","Add control marks","Add ATAC change"),
            c("#b64138",rep("#2e607e",3L),"#00766d"),c(-.54,.08)) +
     labs(title = "D    Balancing closing and other sites",subtitle = "The weights change the contributing population.",
          x = "Closing − other (change in log₂ ratio)")
figure <- ((a | b) / (c | d)) + plot_annotation(title = "At closing ATAC sites the largest GST increase lies outside the center",
       subtitle = "The 401 bp center and flanks 501–2,000 bp on either side are measured within the same adult loci.",
       caption = "DNA changes are in percentage points. C compares ratios of mean signals. D uses within-library ratios and 95% intervals.",
       theme = page)
ggsave(file.path(out,"spatial.pdf"),figure,width = 13,height = 9.2,device = cairo_pdf)
cat("Saved readout, motif and spatial comparisons in",out,"\n")
