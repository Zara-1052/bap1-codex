# 29_polycomb/section_29a2_late_reference.R
# Do plotted H3K27me3 tracks agree with the original call, and which reference intervals were defined independently?
# Unit    One historical acetylated peak or one late reference H3K27me3 interval.
# Inputs  29a1 intervals, 29c04 masks, 02b BAP1_BINS and the late lab BEDs.
# Outputs 29_polycomb/tables/legacy/ original_me3_ac.tsv.gz and late_reference.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a2_late_reference.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/legacy"
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
original <- readRDS(file.path(out,"me3_in_ac.rds"))
files <- anchor_paths()
masks <- readRDS("29_coding/tables/masks.rds")
control <- primary_tracks("me3","ctrl")
mutant <- primary_tracks("me3","mut")
tracks <- c(control,mutant)
stopifnot(length(control)==4L,length(mutant)==4L)

# 29a2.1  A historical reference uses interval midpoints, independent
# of the Bap1 paired signals. Require a clear 4,001 bp neighbourhood.
d <- read_intervals(files["normal_me3"])[chrom %in% autos]
d[,center:=(start+end-1L)%/%2L]
eligible <- overlap_flags(d,masks)$clean & clear_of_masks(centered_region(d,2000L),masks)
write_precise(d[!eligible],file.path(out,"excluded_reference.tsv.gz"))
late <- d[eligible]
point <- centered_region(late,0L)
late[,also_P60:=touching(point,read_intervals(files["P60_me3"]))>0L]
late[,active_reference:=touching(point,read_intervals(files["normal_ac"]))>0L]
late[,held:=chrom %in% heldout]
cat(nrow(late),"eligible reference intervals,",sum(late$also_P60),"covered by P60 peaks\n")

# 29a2.2  Measure the complete acetylated spans, then the 4 kb
# neighbourhoods. The physical identity of controls 1 and 2 was
# reversed on the plotted files. The control mean uses all four.
regions <- rbind(original[,..coordinates],centered_region(late,2000L))
for (track in tracks) {
  value <- signal_at(regions,track,bins)
  original[,(track):=value[seq_len(nrow(original))]]
  late[,(track):=value[nrow(original)+seq_len(nrow(late))]]
  cat(track,"mean height",mean(value),"\n")
}
original[,ctrl:=rowMeans(.SD),.SDcols=control]
original[,mut:=rowMeans(.SD),.SDcols=mutant]
original[,track_fold:=log2((mut+.1)/(ctrl+.1))]
tests <- rbindlist(lapply(list(c("track_fold","Fold"),c("ctrl","Conc_ctrl"),c("mut","Conc_mut")),function(pair) {
  x <- original[[pair[1]]]
  y <- original[[pair[2]]]
  data.table(measure=pair[1],reference=pair[2],rho=cor(x,y,method="spearman"))
}))
print(tests)
print(original[FDR<.05,.(same_sign=sum(track_fold*Fold>0),total=.N)])
write_precise(original,file.path(out,"original_me3_ac.tsv.gz"))
write_precise(late,file.path(out,"late_reference.tsv.gz"))
write_precise(tests,file.path(out,"track_correlations.tsv"))
cat("Saved both original measurement panels in",out,"\n")
