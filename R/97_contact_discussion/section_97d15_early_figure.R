# 97_contact_discussion/section_97d15_early_figure.R
# Which age contrasts are close to equal in the two genotypes?
# Unit is one ratio and its 97.5% library interval in the early lab talk.
# Inputs are the four 97d14 estimates in figure_values.tsv.
# Outputs are 97_contact_discussion/figures/early_comparison.svg and
# tables/early/{axis,geometry,notes}.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d15_early_figure.R

source("shared/precision.R")
tables <- "97_contact_discussion/tables/early"
figures <- "97_contact_discussion/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
effects <- read.delim(file.path(tables,"figure_values.tsv"),
   colClasses=c(ratio_text="character",control_text="character",mutant_text="character"))
zero <- 327
equality <- 718
ticks <- seq(0,1.5,.25)
row_y <- c(78L,124L,181L,227L)
ink <- "#153f57"
muted <- "#42586a"
accent <- "#2e6b8a"
sea <- "#14776f"
rust <- "#a04d20"

# 1. Use zero and the equal-contrast reference to fix a linear scale.
# Keep the unrounded values until placing a mark. A half-unit tie in
# these nonnegative coordinates goes to the larger integer.
place <- function(value) floor(zero+(equality-zero)*value+.5)
axis <- data.frame(value=ticks,label=as.character(ticks),x=place(ticks),
                   top=47L,bottom=257L,reference=ticks==1)
geometry <- data.frame(assay=effects$assay,label=effects$label,y=row_y,
  lower=place(effects$lib_lo),x=place(effects$ratio),upper=place(effects$lib_hi),
  radius=8L,cap=8L,ratio=effects$ratio_text,
  colour=ifelse(effects$assay %in% c("pc","u10_near"),accent,sea))
if (any(geometry$lower<zero | geometry$upper>max(axis$x))) {
  print(geometry)
  stop("Extend the ratio axis to include all bounds")
}
notes <- effects[c("label","unit","control_text","mutant_text","interval_text")]
print(notes)
print(geometry)
write_precise(notes,file.path(tables,"notes.tsv"))
write_precise(axis,file.path(tables,"axis.tsv"))
write_precise(geometry,file.path(tables,"geometry.tsv"))

# 2. Draw the same measured rows, with the absolute age differences
# available in the adjacent notes table. The two Hi-C rows and the two
# DNA rows differ in measurement units but all ratios are dimensionless.
lines <- c(
  '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 314" role="img" aria-labelledby="title explanation">',
  '<title id="title">Age change in separation of matched regions, mutant divided by control</title>',
  sprintf('<desc id="explanation">%s. Lines show 97.5%% library-based Fieller intervals.</desc>',
          paste(paste(geometry$label,geometry$ratio),collapse=", ")),
  '<rect width="1040" height="314" fill="#ffffff"/>',
  '<rect x="16" y="53" width="1008" height="94" rx="6" fill="#e8f1f5"/>',
  '<rect x="16" y="156" width="1008" height="95" rx="6" fill="#e3f3ef"/>',
  sprintf('<g font-family="DejaVu Sans, sans-serif" fill="%s">',ink),
  '<text x="26" y="34" font-size="17" font-weight="bold">Measurement</text>',
  '<text x="327" y="34" font-size="17" font-weight="bold">Age contrast in mutants / controls</text>',
  '<text x="1007" y="34" text-anchor="end" font-size="17" font-weight="bold">Ratio</text>')
for (i in seq_len(nrow(axis))) {
  tick <- axis[i, ]
  rule <- if(tick$reference) 'stroke="#a04d20" stroke-width="2.3" stroke-dasharray="6 4"' else
                               'stroke="#ccd8df" stroke-width="1"'
  lines <- c(lines,sprintf('<path d="M%d %dV%d" %s/>',tick$x,tick$top,tick$bottom,rule),
    sprintf('<text x="%d" y="278" text-anchor="middle" fill="%s" font-size="16">%s</text>',
            tick$x,if(tick$reference) rust else muted,tick$label))
}
for (j in seq_len(nrow(geometry))) {
  r <- geometry[j, ]
  lines <- c(lines,sprintf('<g transform="translate(0 %d)" font-size="20">',r$y),
     sprintf('<text x="33" y="7">%s</text>',r$label),
     sprintf('<path d="M%d -%dV%dM%d 0H%dM%d -%dV%d" fill="none" stroke="%s" stroke-width="3.3"/>',
         r$lower,r$cap,r$cap,r$lower,r$upper,r$upper,r$cap,r$cap,r$colour),
     sprintf('<circle cx="%d" cy="0" r="%d" fill="%s" stroke="white" stroke-width="1.6"/>',
             r$x,r$radius,r$colour),
     sprintf('<text x="1007" y="8" text-anchor="end" font-weight="bold">%s</text></g>',r$ratio))
}
lines <- c(lines,sprintf('<text x="%d" y="302" text-anchor="middle" font-size="16" font-weight="bold" fill="%s">Equal age contrasts</text>',equality,rust),
           '</g></svg>')
writeLines(lines,file.path(figures,"early_comparison.svg"),useBytes=TRUE)
cat("Saved the standalone SVG in",figures,"and all inputs under",tables,"\n")
