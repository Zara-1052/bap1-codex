# 96_matched_centers/section_96mc05_plot_coordinates.R
# Which plotted lengths denote classified calls, and where is the total?
# Unit: one measured group at the two ages or one adult band and its limits.
# Inputs: 96mc04 summaries, 96gd02 age changes and 86c long genes.
# Outputs: tables/drawing_*.tsv and film_*.tsv. Numeric layout only.
# Working directory: research/R
# Rscript 96_matched_centers/section_96mc05_plot_coordinates.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "96_matched_centers/tables"
fig <- "96_matched_centers/figures"
totals <- read.delim(file.path(fig, "totals.tsv"))
bands <- read.delim(file.path(fig, "changes.tsv"))
genes <- read.delim("86_chemical_balance/tables/composition.tsv")
ages <- read.delim("96_gene_development/tables/age_changes.tsv")
fps <- 24L
timing <- c(0,7,16,25,35,46,57,69,80,89,99,110,122,131,142)
out <- tables

# 1. The schematic uses 760 drawing units for 100%. The first rectangle
# extends to total modified CG. Two colored overlays divide its typed part.
bars <- totals %>% mutate(panel = paste0(if_else(code=="c","wt","ko"),tolower(group),"-measurements"),
    left = 112, M_end = left + 7.6 * M, H_end = left + 7.6 * (M+H),
    T_end = left + 7.6*T, grey_units = T_end-H_end)
print(bars %>% select(panel, stage, M_end, H_end, T_end, grey_units))
write_precise(bars, file.path(out, "drawing_bars.tsv"))
# The six effects in the detailed drawing use chromosome limits. The
# zoomed plot of adult change should not show the four-pair t interval here.
dots <- bands %>% mutate(x = 641 + 33 * estimate, x1 = 641 + 33 * genomic_lo,
                          x2 = 641 + 33 * genomic_hi)
write_precise(dots, file.path(out, "drawing_intervals.tsv"))

# 2. The long-gene example has a different population from the 584 genes
# used for the age lines. Keep the typed sum S separate from T even though
# the mean changes both display as 0.01 points.
long <- genes %>% filter(unit == "genes", group == "long_clear",
        metric %in% c("M","H","S","T","F","amount","composition"))
print(select(long,metric,n,mean,genome_lo,genome_hi))
write_precise(long, file.path(out, "drawing_long_genes.tsv"))
lines <- ages %>% filter(mark == "M", side == "high") %>%
    tidyr::pivot_longer(c(P12,adult), names_to = "stage", values_to = "pct") %>%
    mutate(displayed = round(pct,2), x = if_else(stage=="P12",1177,1455),
           y = 1779 - 7.5*displayed, film_x = if_else(stage=="P12",487,1229),
           film_y = 417 + (55 - displayed)*20)
print(select(lines,stage,condition,pct,displayed))
write_precise(lines, file.path(out, "drawing_lines.tsv"))

# 3. In the film, M and H are the only colored lengths. The numerical
# T label includes a fraction of a point more than their sum. Preserve
# the original five-decimal positions separately from full precision.
adult <- filter(totals, stage == "adult") %>% arrange(group,code) %>%
    mutate(index0 = row_number()-1L, x0 = if_else(group=="KR",187,1119),
           y0 = if_else(code=="c",483,602), M_displayed = round(M,5),
           H_displayed = round(H,5), label = sprintf("%.2f%%", T),
           x1 = x0 + 5.65*M_displayed, x2 = x1 + 5.65*H_displayed,
           uncolored_px = x0 + 5.65*T - x2)
print(select(adult,group,condition,M_displayed,H_displayed,label,uncolored_px))
write_precise(adult, file.path(out, "film_bars.tsv"))

# 4. A partly drawn bar is a transition, not an age between P12 and adult.
# Reconstruct the clock and every chart position to distinguish those
# frames from the endpoints, using frame zero for the first frame.
chapters <- data.frame(chapter = seq_len(length(timing)-1L), start = head(timing,-1L),
                       end = tail(timing,-1L)) %>% mutate(first = fps*start, last = fps*end-1)
smooth_step <- function(begin,end,t) {
    f <- pmax(0,pmin(1,(t-begin)/(end-begin)))
    f^2 * (3-2*f)
}
bar_frames <- tidyr::crossing(frame = chapters$first[7]:chapters$last[7], index0 = adult$index0) %>%
    left_join(select(adult,index0,code,x0,x1,x2), by = "index0", relationship = "many-to-one") %>%
    mutate(t = frame/fps - timing[7], delay = 1.3*(code=="m"),
           fraction = smooth_step(.75+delay,2.56+delay,t),
           M_end = x0 + fraction*(x1-x0), H_end = x0 + fraction*(x2-x0),
           label_opacity = smooth_step(2+delay,2.62+delay,t))
line_frames <- lines %>% select(condition,stage,film_x,film_y) %>%
    tidyr::pivot_wider(names_from = stage, values_from = c(film_x,film_y)) %>%
    tidyr::crossing(frame = chapters$first[9]:chapters$last[9]) %>%
    mutate(t = frame/fps - timing[9], fraction = smooth_step(.9,4.1,t),
           x = film_x_P12 + fraction*(film_x_adult-film_x_P12),
           y = film_y_P12 + fraction*(film_y_adult-film_y_P12))
write_precise(chapters, file.path(out,"film_timing.tsv"))
write_precise(bar_frames, file.path(out,"film_bar_positions.tsv"))
write_precise(line_frames, file.path(out,"film_line_positions.tsv"))
cat("Saved quantitative drawing coordinates in", out, "\n")
