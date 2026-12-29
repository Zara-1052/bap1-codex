# 39_contact_reviews/section_39n_preference_figure.R
# Is weaker preference among strong H3K27me3 sites confined to long distances?
# Unit  one library point or one contact effect with a 95% Welch interval
# Inputs  39g2 opportunities, 39i1–2 all-pair fits, 39j1 and 39j3 loop samples
# Outputs  39_contact_reviews/figures/{preference.pdf,preference_original.pdf}
#          and tables/preference_{points,means,intervals}.tsv
# Working directory  research/R. Rscript 39_contact_reviews/section_39n_preference_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
figures <- "39_contact_reviews/figures"
dir.create(figures, showWarnings = FALSE)
measurements <- fread(file.path(out,"by_library.tsv"))
counts <- fread(file.path(out,"support.tsv"))
estimates <- fread(file.path(out,"contrasts.tsv"))[scheme == "balanced" & comparison == "adult"]
versions <- c(bed = file.path(out,"loop_bed"), lab = out)
bands <- c("short","middle","long","trans")
distances <- c("0.1 to <1 Mb","1 to <3 Mb","≥3 Mb","Trans")
colours <- c(ctrl = green,mut = rust)
genotype <- c(ctrl = "Control", mut = "Bap1 mutant")
horizontal <- axis_theme + theme(panel.grid.major.x = element_line(colour = "#dce4e9",linewidth = .35),
                                   axis.text.y = element_text(size = 9.6),legend.position = "bottom")

# 39n.1  Compare each library with the other two in its group -------------
# Dots are observed / expected on a log₂ axis. Each line joins the
# geometric means of independent genotype groups, not matching mice.
points <- measurements[scheme == "balanced" & panel == "hub"]
setorder(points,age,band,genotype,sample)
points[, row := 4L - match(band,bands) + ifelse(genotype == "ctrl",.125,-.125)]
points[, `:=`(x = 2^preference, y = row + c(-.075,0,.075)), by = .(age,band,genotype)]
means <- points[, .(x = 2^mean(preference), y = row[1L], n = .N), by = .(age,band,genotype)]
stopifnot(all(means$n == 3L))
write_precise(points, file.path(out,"preference_points.tsv"))
write_precise(means, file.path(out,"preference_means.tsv"))
sample_panel <- function(stage, title) {
    ggplot(points[age == stage],aes(x,y)) +
        geom_vline(xintercept = 1,linetype = "dashed",colour = text_alt,linewidth = .4) +
        geom_path(data = means[age == stage],aes(group = band),linewidth = .5,colour = "#91a4b2") +
        geom_point(aes(shape = genotype, fill = genotype),stroke = .5,size = 2.9,colour = "white") +
        scale_x_continuous(transform = "log2",breaks = c(1,1.5,2,3,4,6),limits = c(.88,6.5),
                           labels = c("1","1.5","2","3","4","6")) +
        scale_y_continuous(breaks = 3:0,labels = distances,limits = c(-.53,3.53),expand = c(0,0)) +
        scale_fill_manual(values = colours,labels = genotype) +
        scale_shape_manual(values = c(ctrl = 21,mut = 22),labels = genotype) +
        labs(title = title, x = "Observed / expected after adjusting for contact totals",y = NULL) + horizontal
}
a <- sample_panel("P13","A   P13 preference among the strongest 430 sites")
b <- sample_panel("adult","     Adult preference at the same sites")
top <- (a | b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")

# 39n.2  At short distances separate opportunity from preference ----------
# Only the two loop rows depend on the 30d coordinates. The comparison
# of all strong to all ordinary bins uses the complete common mask.
percent <- function(x) sub("^-","−",sprintf("%+.1f%%",x))
all_intervals <- list()
for (version in names(versions)) {
    loops <- fread(file.path(versions[[version]],"short_loops.tsv"))[scheme == "balanced" &
                comparison == "adult" & panel == "both_PC"]
    support <- fread(file.path(versions[[version]],"loop_support.tsv"))
    short <- distant <- list()
    sets <- c("hub","ordinary","P13","adult")
    titles <- c("Top 0.5%","Ranks 2.5–12%","P13 loop candidates","Adult loop candidates")
    for (j in seq_along(sets)) {
        label <- sets[j]
        n <- if (j <= 2L) counts[panel == label & band == "short", pairs] else
                    support[selection == label & panel == "both_PC", unique]
        for (kind in c("enrichment","preference")) {
            result <- if (j <= 2L) estimates[panel == label & metric == kind & band == "short"] else
                             loops[selection == label & metric == kind]
            stopifnot(nrow(result) == 1L)
            short[[length(short)+1L]] <- data.table(panel = "B", category = label, code = kind,
                row = 4L - j, y = 4L - j + ifelse(kind == "enrichment",.14,-.14), n,
                descriptor = paste0(titles[j],"\n",format(n,big.mark = ",")," pairs"),
                x = result$pct, low = result$pct_lo, high = result$pct_hi, label = percent(result$pct))
        }
    }

    # 39n.3  Compare the distal deficit after requiring shared opportunity
    sets <- c("hub","hub_joint","hub_nohox","ordinary")
    titles <- c("Top 0.5%","Same bins at all ranges","Excluding Hox ±1 Mb","Ranks 2.5–12%")
    for (j in seq_along(sets)) {
        label <- sets[j]
        n <- counts[panel == label & band == "trans", all_bins]
        for (distance in c("long","trans")) {
            result <- estimates[panel == label & metric == "preference" & band == distance]
            stopifnot(nrow(result) == 1L)
            distant[[length(distant)+1L]] <- data.table(panel = "C",category = label,code = distance,
                row = 4L - j, y = 4L - j + ifelse(distance == "long",.14,-.14), n,
                descriptor = paste0(titles[j],"\n",format(n,big.mark = ",")," bins"),
                x = result$pct, low = result$pct_lo, high = result$pct_hi, label = percent(result$pct))
        }
    }
    all_intervals[[version]] <- rbindlist(c(short,distant))
    print(all_intervals[[version]][category %in% c("hub","P13","adult"), .(panel,category,code,n,x,low,high)])
}
intervals <- rbindlist(all_intervals,idcol = "version")
write_precise(intervals,file.path(out,"preference_intervals.tsv"))

# 39n.4  A percentage change of zero indicates equal group preferences ----
interval_panel <- function(records, title, legend, colours, shapes, ticks, limits) {
    labels <- records[!duplicated(row), descriptor]
    ggplot(records,aes(x,y,colour = code)) +
        geom_vline(xintercept = 0,linetype = "dashed",colour = text_alt,linewidth = .4) +
        geom_hline(yintercept = c(.5,1.5,2.5),colour = "#e3eaee",linewidth = .4) +
        geom_segment(aes(x = low,xend = high,yend = y),linewidth = .8) +
        geom_point(aes(shape = code),size = 2.6) +
        geom_text(aes(label = label),x = limits[2L],hjust = 1,size = 3.2,show.legend = FALSE) +
        scale_x_continuous(breaks = ticks,limits = limits,expand = expansion(mult = c(.02,.01))) +
        scale_y_continuous(breaks = 3:0,labels = labels,limits = c(-.49,3.5),expand = c(0,0)) +
        scale_colour_manual(values = colours,labels = legend) +
        scale_shape_manual(values = shapes,labels = legend) +
        labs(title = title,x = "Mutant vs control (%)",y = NULL) + horizontal
}
for (name in names(versions)) {
    short <- intervals[version == name & panel == "B"]
    distant <- intervals[version == name & panel == "C"]
    left <- interval_panel(short,"B   Short cis contacts in adults",
             c(enrichment = "Distance only",preference = "Also adjust for totals"),
             c(enrichment = text_alt,preference = purple),c(enrichment = 18,preference = 16),
             c(-10,0,10,20),c(-10,34))
    right <- interval_panel(distant,"C   Distant preference in adults",
             c(long = "≥3 Mb",trans = "Trans"),c(long = green,trans = purple),c(long = 15,trans = 16),
             seq(-40,10,10),c(-45,25))
    rule <- if (name == "lab") "Historical lab coordinates" else "Corrected BED starts"
    page <- (top / (left | right)) + plot_layout(heights = c(1,1.02)) +
       plot_annotation(title = "Distant contact preference falls most at strong H3K27me3 sites",
          subtitle = paste("Mouse cerebellum   ·   25 kb Hi-C   ·   Three libraries per genotype and age   ·  ",rule),
          caption = paste("A shows individual libraries on a log scale. B and C show geometric mean changes with nominal 95% Welch intervals.",
             "The adjusted reference preserves each bin’s contact total at that range or with that chromosome. C uses this reference throughout.",
             "Ranks begin at the strongest control signal. Loop pairs need two distal H3K27me3 anchors lacking H3K27ac. There is no differential cutoff.",sep = "\n"),
          theme = page_theme)
    path <- file.path(figures, if (name == "lab") "preference_original.pdf" else "preference.pdf")
    ggsave(path,page,width = 13.4,height = 9.4,device = cairo_pdf,bg = "white")
    cat("Saved",path,"\n")
}
