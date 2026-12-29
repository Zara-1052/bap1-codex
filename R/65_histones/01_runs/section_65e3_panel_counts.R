# 65_histones/01_runs/section_65e3_panel_counts.R
# Which reported denominators, directions and PC labels could distinguish the figure versions?
# Unit    A candidate DiffBind report in the text or the stored graphics.
# Inputs  65c run inventory, 65e BED comparisons, 65e2 PNG paths, stored panel inspection.
# Outputs 65_histones/01_runs/tables/{panel_candidates,png_readings,age_claims,
#         width_revision,old_atac_art}.tsv.
# From research/R run   Rscript 65_histones/01_runs/section_65e3_panel_counts.R

source("shared/precision.R")
folder <- "65_histones/01_runs/tables"
inventory <- read.delim(file.path(folder,"run_inventory.tsv"))
paths <- read.delim(file.path(folder,"run_paths.tsv"))
graphics <- read.delim(file.path(folder,"png_files.tsv"))
exports <- read.delim(file.path(folder,"export_matches.tsv"))
data.table::setDTthreads(1L)

# 1. Read the displayed call count and variance shares from each
# actual PNG. Missing axes mean no PCA image. The PC direction
# and colors can reverse across different plotting calls.
readings <- read.table(text="
name shown PC1 PC2
H2AK119ub_adult_BAP1 7203 77 7
H2AK119ub_adult_BAP1_v2 11700 66 7
H2AK119ub_adult_BAP1_v3 7414 74 7
earlylate_v2 14211 74 7
K119ub_P12_08052025 6 NA NA
250823_Bap1_early_K119ub 2838 74 9
261008_P12K119ub_originaldb 6 NA NA
H3K27ac_adult_BAP1 8736 75 10
H3K27ac_early_BAP1 1096 83 7
K27ac_P12_08052025 1765 74 9
261031_P12_K27ac_fullpeak 6716 75 11
H3K27me3_adult_BAP1 2936 75 9
H3K27me3_early_BAP1 3 NA NA
K27me3_P12_08052025_CT 3507 71 13
261031_P12_K27me3_fullpeak 10337 75 13
",header=TRUE)
graphics$md5 <- unname(tools::md5sum(graphics$file))
k <- match(graphics$run_dir,readings$name)
stopifnot(!anyNA(k),!anyNA(graphics$md5))
graphics$shown <- ifelse(graphics$plot=="PCA",NA,readings$shown[k])
graphics$PC1 <- ifelse(graphics$plot=="PCA",readings$PC1[k],NA)
graphics$PC2 <- ifelse(graphics$plot=="PCA",readings$PC2[k],NA)
write_precise(graphics,file.path(folder,"png_readings.tsv"))

# 2. The figure legends constrain replicate counts. They do not
# establish which file was submitted. In particular a consensus
# may come from more peak files than the number of BAMs counted.
map <- read.table(text="
item related version report
1B S1D/E A p12_ub_08052025
1B S1D/E B p12_ub_250823
1B S1D/E excluded p12_ub_early_2025-05
1C S1D/F A adult_ub_v2_401
1C S1D/F B adult_ub_fullpeak_ap
1C S1D/F excluded adult_ub_original_401
1C S1D/F excluded adult_ub_v3_401
2A S3A/B A p12_ac_08052025
2A S3A/B B p12_ac_261031_fullpeak
2A S3A/B excluded p12_ac_early_2025-05
2B S3A/C A adult_ac_401
2B S3A/C B adult_ac_fullpeak_ap
3A S4A/B A p12_me3_08052025_CT
3A S4A/B B p12_me3_261031_fullpeak
3A S4A/B excluded p12_me3_early_2025-05
3B S4A/C A adult_me3_401
3B S4A/C B adult_me3_fullpeak_ap
",header=TRUE)
j <- match(map$report,inventory$label)
stopifnot(!anyNA(j),identical(paths$label,inventory$label))
d <- inventory[j,]
k <- match(paths$name[j],readings$name)
panels <- data.frame(map,d[c("mark","age","rows","sig","up","down","max_neglog10_fdr")],
    pct_gain=100*d$up/d$rows,pct_loss=100*d$down/d$rows,called_pct=100*d$sig/d$rows,
    shown=readings$shown[k],PC1=readings$PC1[k],PC2=readings$PC2[k])
# The adult full-peak v3 version survived as only two BED exports.
# No population denominator or fraction can be recovered from them.
old <- subset(exports,grepl("H2AK119ub_v3_fullpeak",file,fixed=TRUE))
counts <- old$rows[match(c("up","down"),old$direction)]
extra <- data.frame(item="1C",related="S1D/F",version="excluded",report="adult_ub_v3_fullpeak_exports",
     mark="H2AK119ub",age="adult",rows=NA_integer_,sig=sum(counts),up=counts[1],down=counts[2],
     max_neglog10_fdr=NA,pct_gain=NA,pct_loss=NA,called_pct=NA,shown=NA,PC1=NA,PC2=NA)
panels <- rbind(panels,extra)
print(panels[c("item","version","report","rows","sig","up","down")],row.names=FALSE)
write_precise(panels,file.path(folder,"panel_candidates.tsv"))

# 3. Distinguish the number of calls from the fraction tested.
# These are descriptive comparisons of separate fits. The tested
# regions, sample sets and power can differ substantially by age.
keep <- subset(panels,version %in% c("A","B"))
compare <- merge(subset(keep,age=="P12"),subset(keep,age=="adult"),
                 by=c("mark","version"),suffixes=c("_P12","_adult"))
compare$adult_over_early_calls <- compare$sig_adult/compare$sig_P12
compare$adult_minus_early_pp <- compare$called_pct_adult-compare$called_pct_P12
compare$loss_over_gain_early <- compare$down_P12/compare$up_P12
compare$loss_over_gain_adult <- compare$down_adult/compare$up_adult
print(compare[c("mark","version","adult_over_early_calls","adult_minus_early_pp")])
write_precise(compare,file.path(folder,"age_claims.tsv"))

# 4. The first Methods note cited different sub-150 bp totals.
# Show the correction on both the stored and BED widths. Using
# a minimum within each genotype before merging can remove even a
# wider combined interval. Reconstruct those lists in 65d2.
widths <- read.delim(file.path(folder,"short_peaks.tsv.gz"))
adult <- subset(inventory,grepl("^adult_.*_fullpeak_ap$",label))
revised <- data.frame(adult[c("label","n_width_lt150","n_BED_lt150","width_min","min_BED")],
           first_note=c(44,20,9))
revised$change <- revised$n_BED_lt150-revised$first_note
stopifnot(all(vapply(revised$label,function(id) sum(widths$label==id),integer(1))==revised$n_BED_lt150))
print(revised)
write_precise(revised,file.path(folder,"width_revision.tsv"))

# 5. One older S6 artwork exists. Its redrawn ATAC PCA has its
# first axis mirrored relative to the stored package PNG. Preserve
# the artwork's mismatched H2AK119ub x-axis label as an observation.
base <- Sys.getenv("LAB_2","/data2/rs_256")
images <- file.path(base,c("hic/cool/mariner_hi-c/figs/ai/Fig S6 - ATAC (1).png",
             "workdir/DPA/fin_forfigures/ATAC_adult_Bap1_all/ATAC_adult_Bap1_all_PCA_plot.png"))
art <- data.frame(path=images,md5=unname(tools::md5sum(images)),PC1=67,PC2=7,
     controls_to_left=c(TRUE,FALSE),peaks=c(80061,NA),gains=c(7620,NA),losses=c(3744,NA),
     MA_axis=c("log10(H2AK119ub concentration)",NA))
write_precise(art,file.path(folder,"old_atac_art.tsv"))
cat("Saved directly observed labels and matched report alternatives in",folder,"\n")
