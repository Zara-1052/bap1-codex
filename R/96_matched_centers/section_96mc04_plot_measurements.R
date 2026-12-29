# 96_matched_centers/section_96mc04_plot_measurements.R
# Which parts of the matched-center illustration can be measured?
# Unit: group means in the two age cohorts and adult differences by band.
# Inputs: 96mc01 absolute and paired levels, 84l genomic intervals.
# Outputs: figures/centers.pdf, bar_segments.tsv, totals.tsv and changes.tsv.
# Working directory: research/R
# Rscript 96_matched_centers/section_96mc04_plot_measurements.R

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(patchwork)
})
source("shared/precision.R")
out <- "96_matched_centers/figures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tables <- "96_matched_centers/tables"
levels <- read.delim(file.path(tables,"levels.tsv"))
effects <- read.delim(file.path(tables,"center_and_flank.tsv"))
ranges <- read.delim("84_spatial_recount/figures/position_complete.tsv")
titles <- c(KR = "Higher H3K4me3 and RING1B", Ac = "Lower H3K27ac")
bands <- c(core = "Center (500 bp)", mid = "1–2 kb", outer = "3–12.5 kb")

# 1. The colored lengths for 5mCG and 5hmCG end just before the total.
# Add the untyped remainder so the entire bar sums to the reported T.
rows <- levels %>% mutate(y = if_else(stage == "P12", 3.4, 1.5) - .72 * (code == "m"))
segments <- bind_rows(
    transmute(rows, group, stage, condition, y, mark = "M", left = 0, right = M),
    transmute(rows, group, stage, condition, y, mark = "H", left = M, right = typed),
    transmute(rows, group, stage, condition, y, mark = "untyped", left = typed, right = T))
print(rows %>% select(group,stage,condition,M,H,untyped,T))
write_precise(segments,file.path(out,"bar_segments.tsv"))
write_precise(rows,file.path(out,"totals.tsv"))

# 2. The interval from four pairs and the chromosome interval answer
# different questions. Keep them distinct even where the marks coincide.
genomic <- ranges %>% filter(panel == "A") %>%
    transmute(group = comparison, zone, genomic_lo = lo, genomic_hi = hi)
change <- effects %>% left_join(genomic, by = c("group","zone"), relationship = "one-to-one") %>%
    mutate(y = 4 - match(zone, names(bands)))
stopifnot(!anyNA(change))
print(change)
write_precise(change, file.path(out, "changes.tsv"))

# 3. Redraw from the tables. A band on both sides contributes a single
# effect. The outer samples can overlap across neighboring anchors.
bars <- read.delim(file.path(out, "bar_segments.tsv"))
sums <- read.delim(file.path(out, "totals.tsv"))
plot_change <- read.delim(file.path(out, "changes.tsv"))
bars$group <- factor(bars$group, levels = names(titles))
sums$group <- factor(sums$group, levels = names(titles))
plot_change$group <- factor(plot_change$group, levels = names(titles))
panels <- facet_wrap(~group, nrow = 1, labeller = as_labeller(titles))
base <- theme_minimal(base_size = 11.5) + theme(legend.position = "top",
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    panel.spacing.x = grid::unit(2,"lines"), plot.title = element_text(face = "bold", size = 12))
bar_plot <- ggplot(bars) + panels + base +
    geom_rect(aes(xmin = left, xmax = right, ymin = y-.26, ymax = y+.26, fill = mark)) +
    geom_text(data = sums, aes(T+2,y,label = sprintf("%.2f%%",T)), hjust = 0, size = 3.5) +
    scale_fill_manual(values = c(M="#BA532F",H="#03776E",untyped="#8D99A0"),
            breaks = c("M","H","untyped"),labels = c("5mCG","5hmCG","Untyped"),name=NULL) +
    scale_y_continuous(breaks = c(3.4,2.68,1.5,.78),
                       labels = c("P12 control","P12 mutant","Adult control","Adult mutant")) +
    scale_x_continuous(limits = c(0,100),expand = c(0,0)) +
    labs(x="Percent of measured CGs",y=NULL,title="A    Total modification at the center rises with age")
change_plot <- ggplot(plot_change, aes(x = estimate)) + panels + base +
    geom_vline(xintercept = 0, colour = "#71808A", linetype = 2) +
    geom_segment(aes(x=genomic_lo,xend=genomic_hi,y=y+.11,yend=y+.11,colour="Genome"),linewidth=.95) +
    geom_segment(aes(x=pool_lo,xend=pool_hi,y=y-.11,yend=y-.11,colour="Pools"),linewidth=.95) +
    geom_point(aes(y=y+.11,colour="Genome"),size=2.3) +
    geom_point(aes(y=y-.11,colour="Pools"),size=2.3) +
    geom_text(aes(x=13,y=y,label=sprintf("%+.2f",estimate)),hjust=1,size=3.4) +
    scale_y_continuous(breaks=3:1, labels=unname(bands),limits=c(.55,3.45)) +
    scale_x_continuous(breaks=seq(-10,10,5),limits=c(-10,13.4)) +
    scale_colour_manual(values=c(Genome="#143C58",Pools="#865398"),
        labels=c(Genome="Chromosome omissions",Pools="Four adult pool pairs"),name="95% interval") +
    labs(x="Adult mutant minus control (percentage points)", y=NULL,
         title="B    The groups differ most at the center")
overview <- bar_plot / change_plot + plot_layout(heights=c(1,1)) +
    plot_annotation(title="Similar relative H2AK119ub gains accompany opposite changes in modified CG",
        subtitle="The 500 bp centers were selected for a normal gain. Chromatin measurements span the central 1 kb.",
        caption="Both age cohorts contain four pools per genotype. P12 and adult tissue came from different animals.",
        theme=theme(plot.title=element_text(size=15,face="bold",colour="#15344D"),
                    plot.caption=element_text(hjust=0,size=9.5)))
ggsave(file.path(out,"centers.pdf"),overview,width = 10.9,height = 8,device=cairo_pdf)
cat("Saved the two age comparisons, interval definitions and PDF under", out, "\n")
