# 66_noncg/section_66u1_figure_values.R
# Which windows, library points and model versions appear in the three GST figures?
# Unit  a plotted point, fitted comparison or interval in the original order
# Inputs  66h, 66k, 66l, 66m, 66n and 66o tables
# Outputs  66_noncg/tables/plot_{readout,motif,spatial}.rds and plot_counts.tsv
# Working directory  research/R. Rscript 66_noncg/section_66u1_figure_values.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
folder <- "66_noncg/tables"
read <- function(file) fread(file.path(folder,file),na.strings = c("NA",""))
ages <- c("P12","P13","adult")
# 66u1.1  Keep one symbol per preparation and biological replicate
# Points are offset only for display. Every line between two groups
# must meet the same library at both ends. The first render omitted
# these horizontal shifts on the connecting lines.
place_dots <- function(d,positions) {
    setorder(d,batch,replicate)
    d[, x := match(position,positions) - 1L]
    d[, `:=`(center = x + ifelse(condition == "ctrl",-.15,.15),
             shape = ifelse(batch == "250724","diamond","circle"))]
    d[, `:=`(offset = seq(-.075,.075,length.out = .N),mean = mean(log2ratio)),by = .(position,condition)]
    d[, dot := center+offset]
    stopifnot(!anyNA(d$dot),!anyDuplicated(d,by = c("position","track")))
    d
}

# 66u1.2  Peak response, pairwise support, chromosome prediction and age
# Keep every observed CAC value, including ones beyond the displayed
# x range. The y-coordinate is the cumulative proportion up to that rank.
gst <- readRDS(file.path(folder,"GST401_inputs.rds"))
curves <- gst[is.finite(CAC_delta),.(chr,start,end,row,group,CAC_delta)]
setorder(curves,group,CAC_delta)
curves[, `:=`(fraction = seq_len(.N)/.N,n = .N),by = group]
print(curves[,.(n = .N,median = median(CAC_delta),outside = sum(CAC_delta < -19 | CAC_delta > 36)),by = group])
pair_fields <- c("m3201_c3139","m3391_c3139","m3201_c3200","m3391_c3200")
groups <- data.table(group = c("down","invariant","up","up","up"),
                   subset = c("clean","clean","clean","sec56_CGnotincr","CpGabsent"),index = 0:4)
pilot <- read("pilot_pair_summary.tsv.gz")[feature == "GST401" & aggregation == "matched_pair" & context == "CAC"]
paired <- melt(pilot[groups,on = c("group","subset")],id.vars = c("method","group","subset","delta_pp","index"),
           measure.vars = pair_fields,variable.name = "comparison",value.name = "pp",variable.factor = FALSE)
paired[, x := index + ifelse(method == "emseq",-.125,.125)]
paired[, dot := x + seq(-.055,.055,length.out = 4L)[match(comparison,pair_fields)]]
fits <- read("GST401_sensitivity.tsv")[outcome == "Fold" & subgroup %in% c("clean","below_threshold") &
                  model %in% c("old","new","new_CAC","new_CH")]
tile <- read("GST_library_ratios.tsv")[selector == "emseq" & context == "CAC" &
                     population == "all" & role == "primary"]
tile[,position := stage]
readout <- list(curves = curves,pilot = paired,models = fits,tiles = place_dots(tile,ages))
saveRDS(readout,file.path(folder,"plot_readout.rds"))

# 66u1.3  Contrast segment pairs per adult library, with original directions
# Keep the primary pair set separate from GC, CpG, repeat and peak masks.
point <- read("motif_matched_libraries.tsv.gz")[selector == "emseq_CAother" & subset == "main" &
         mark == "gst" & stage == "adult" & role == "primary" & level %in% c("high","low")]
point[,position := level]
point <- place_dots(point,c("low","high"))
stopifnot(all(point[,max(dot)-min(dot),by = track]$V1 > .99))
models <- read("motif_matched_contrasts.tsv")[level == "difference" & batch == "primary"]
assays <- data.table(stage = c("P12","P13",rep("adult",4L)),mark = c("gst","gst","gst","ub","ac","atac"))
specific <- models[selector == "emseq_CAother" & subset == "main"][assays,on = c("stage","mark")]
pair_types <- data.table(selector = c(rep("emseq_CAother",5L),"wgbs_CAother"),
       subset = c("main","exactGC","noCG","noRepeat","noGST_peak","main"))
variants <- models[stage == "adult" & mark == "gst"][pair_types,on = c("selector","subset")]
fragments <- read("fragment_contrasts.tsv")[assay == "motif" & group == "high_minus_low" & subset == "main" &
                   counting == "map30_unique" & stage == "adult" & batch == "primary"]
fragments <- fragments[match(c("all","[1,100)","[100,180)","[180,501)"),span)]
motif <- list(points = point,specificity = specific,variants = variants,fragments = fragments)
saveRDS(motif,file.path(folder,"plot_motif.rds"))

# 66u1.4  Return to accessibility losses. One center lacks any measured CAC.
# Keep aggregation after averaging distinct from a per-library log ratio.
closing <- read("spatial_GST_libraries.tsv")[assay == "atac" & group == "loss" & subset == "all"]
cac <- read("combined_contrasts.tsv")[assay == "ATAC" & group == "loss" & context == "CAC"]
chemistry <- rbindlist(lapply(c("core","flank"),function(zone) {
    one <- cac[subset == zone]
    values <- c(closing[[paste0(zone,"_mc")]][1],closing[[paste0(zone,"_hmc")]][1],one$delta_locus)
    data.table(zone,mark = c("5mCG","5hmCG","Modified CAC"),n = c(rep(closing$n[1],2L),one$n_observed),value = values)
}))
print(chemistry)
signals <- closing[role == "primary"]
signals[, `:=`(position = stage,log2ratio = log2(core/flank))]
recovered <- as.integer(sub(".*_","",signals$track))
stopifnot(all(signals$replicate == recovered))
forecasts <- read("calibration_relative.tsv")[training == "other"]
forecasts <- forecasts[match(c("monotone","two_densities","chemistry","chem_ATAC","chem_all"),model)]
balanced <- read("calibration_matched.tsv")[subset == "difference"]
balanced <- balanced[match(c("all","two_sq","chemical","plus_baseline","plus_ATAC"),model)]
spatial <- list(chemistry = chemistry,signals = place_dots(signals,ages),forecasts = forecasts,balanced = balanced)
saveRDS(spatial,file.path(folder,"plot_spatial.rds"))

audit <- rbindlist(lapply(list(readout = readout,motif = motif,spatial = spatial),
                 function(x) data.table(panel = names(x),n = vapply(x,nrow,1L))),idcol = "figure")
print(audit)
write_precise(audit,file.path(folder,"plot_counts.tsv"))
cat("Saved all three four-panel plot datasets in",folder,"\n")
