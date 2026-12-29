# From research/R run   Rscript verification/rna/check_13e.R
observed <- "13_cell_state/tables"
reference <- "../investigations/rna/tables"
plot_table <- function(x) read.delim(file.path(observed,paste0("plot_",x,".tsv")))
raw <- read.delim(file.path(reference,"cell_marker_panel_sensitivity.tsv"))
target <- plot_table("targeted")
ix <- match(paste(target$source,target$panel_or_gene,target$model),paste(raw$source,raw$panel_or_gene,raw$model))
stopifnot(nrow(target) == 68L,!anyNA(ix),!anyDuplicated(ix),all(target$ring == (raw$padj_panels[ix] < .05)))
for (field in c("log2_effect","ci95_low","ci95_high")) {
  stopifnot(max(abs(target[[field]] - raw[[field]][ix])) < 1e-12)
}
ref <- subset(read.delim(file.path(reference,"xu_reference_signature_effects.tsv")),top_n == 100 & model == "adjusted")
sorted <- plot_table("sorted_nuclei")
ix <- match(paste(sorted$source,sorted$cell_class), paste(ref$source,ref$cell_class))
stopifnot(nrow(sorted) == 30L,!anyNA(ix),!anyDuplicated(ix),all(sorted$ring == (ref$padj_classes[ix] < .05)))
for (field in c("log2_effect","ci95_low","ci95_high")) {
  stopifnot(max(abs(sorted[[field]] - ref[[field]][ix])) < 1e-12)
}
d <- subset(read.delim(file.path(reference,"rna_developmental_alignment_crossfit.tsv")),min_control_mean == 50)
points <- plot_table("control_splits")
medians <- plot_table("control_medians")
fractions <- plot_table("development_direction")
labels <- c(TAD = "p12_tads",Alternate = "p12_early_modality",Salmon = "salmon_all")
for (name in names(labels)) {
  current <- d[d$source == labels[[name]], ]
  shared <- current$split == "shared_all_controls"
  for (method in c("pearson","spearman")) {
    value <- points[points$source == name & points$method == method, ]
    m <- medians[medians$source == name & medians$method == method, ]
    reference_values <- current[[method]][!shared]
    stopifnot(identical(value$split, current$split[!shared]),length(reference_values) == 35L,
              max(abs(value$r - reference_values)) < 1e-12,
              abs(m$median - median(reference_values)) < 1e-12,
              abs(m$shared - current[[method]][shared]) < 1e-12)
  }
  for (dir in c("up","down")) {
    bar <- fractions[fractions$source == name & fractions$direction == dir, ]
    opposite <- mean(current[[paste0("genotype_",dir,"_strong_opposite_development_fraction")]][!shared])
    concordant <- mean(current[[paste0("genotype_",dir,"_strong_concordant_development_fraction")]][!shared])
    stopifnot(nrow(bar) == 3L,max(abs(bar$fraction-c(opposite,concordant,1-opposite-concordant))) < 1e-12)
  }
}
cat("Checked all 68 historical points, 30 external marker contrasts, 210 split correlations, 6 shared comparisons and 6 stacked bars.\n")
