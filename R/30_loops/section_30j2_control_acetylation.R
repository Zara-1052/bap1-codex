# 30_loops/section_30j2_control_acetylation.R
# Which control H3K27ac measurements and peak assignments entered each loop panel?
# Unit  one H3K27ac-positive loop end, counting a shared end at every loop
# Inputs  30b, 30f, 30i, 31a, the H3K27ac workbook with chrX and H3K27acCtrl.bw
# Outputs  30_loops/tables/ac_{source_arms,signal_by_width,signal_arms,grade_input}.tsv[.gz]
# Working directory  research/R. Rscript 30_loops/section_30j2_control_acetylation.R

suppressPackageStartupMessages({library(GenomicRanges);library(data.table);library(readxl)})
source("shared/formats.R")
source("shared/precision.R")
source("30_loops/acetylation_signal.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
workbook <- file.path(lab,"hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_H3K27ac_annotated.xlsx")
track <- file.path(lab,"hic/ref_bigwigs/H3K27acCtrl.bw")
out <- "30_loops/tables"
keys <- c("chrom","start","end")
pairs <- fread(file.path(out,"membership.tsv.gz"))
candidates <- fread(file.path(out,"adult_candidates.tsv.gz"))
marks <- fread(file.path(out,"adult_anchor_labels.tsv.gz"))
peaks <- readRDS("31_panels/tables/paper_peaks.rds")$adult$K27ac
sheet <- as.data.table(read_xlsx(workbook,sheet="Output",range=cell_cols("A:N")))
sheet[,source_row := .I+1L]

# 30j2.1  Restore the earlier candidate population, including chromosome X
# The first layout used coverage-normalized 5 by 5 windows before the
# autosomal mask and 3 by 3 count refit. Its annotated export was removed.
# The 30b winners allow us to reconstruct the implied selection and test
# the two numbers left in the manuscript notes.
old <- candidates[historical==TRUE][order(cluster)]
# The merged file kept its original resolution-specific ID. It repeats
# between resolutions. Retain cluster and both coordinates throughout.
old[,loop_id := old_id]
old[,direction := fcase(old_q>=.05,"non_significant",
                        old_fc>0,"up_in_mutant", default="down_in_mutant")]
old[,anchor1_ac := marks[old,on=.(chrom=chr1,start=start1,end=end1),legacy_ac]]
old[,anchor2_ac := marks[old,on=.(chrom=chr2,start=start2,end=end2),legacy_ac]]
old[,logFC := old_fc]
old[,rule := "mariner_vc"]
stopifnot(!anyNA(old$anchor1_ac),!anyNA(old$anchor2_ac))
at_anchors <- function(d) {
    left <- d[anchor1_ac==TRUE,.(rule,loop_id,cluster,anchor=1L,
                                 chrom=chr1,start=start1,end=end1,logFC,direction)]
    right <- d[anchor2_ac==TRUE,.(rule,loop_id,cluster,anchor=2L,
                                  chrom=chr2,start=start2,end=end2,logFC,direction)]
    rbind(left,right)
}
arms <- rbind(at_anchors(old),at_anchors(pairs[rule %in% c("historical","lab","finest")]))
arms[,loop_number := as.integer(sub("loop_","",loop_id))]
arms[,release_row := fifelse(rule=="mariner_vc",cluster+1L,loop_number)]
setorder(arms,rule,release_row,anchor)
stopifnot(!anyDuplicated(arms,by=c("rule","cluster","anchor")))
print(arms[,.(ends=.N,loops=uniqueN(cluster),chrX=sum(chrom=="chrX")),by=rule])
write_precise(arms,file.path(out,"ac_source_arms.tsv.gz"))

# 30j2.2  Reproduce the historical BigWig means and compare with native runs
# The default BigWig reader uses the coarsest stored layer no wider than
# half the requested span. Here that changes the 10 and 25 kb measurements.
# The 5 kb requests use raw runs. Also measure all widths from those runs.
positions <- unique(arms[,..keys])
zoom <- read_ac_zoom(track)
positions[,width := end-start]
stopifnot(all(positions$width/2<zoom$next_span),all(positions$start>=0L))
positions[,use_summary := width/2>=zoom$span]
cat("Summary bin width",zoom$span,"bp. Next width",zoom$next_span,"bp.\n")
measurements <- list()
for (ch in unique(positions$chrom)) {
    local <- positions[chrom==ch]
    runs <- read_bigwig(track,ch)
    native <- mean_at_arms(local,runs)
    reduced <- mean_at_arms(local,zoom$rows[chrom==ch],summary_layer=TRUE)
    stopifnot(all(native$bases==local$width))
    local[,native_mean := native$signal]
    local[,summary_mean := reduced$signal]
    local[,summary_bp := reduced$bases]
    local[,summary_area := reduced$area]
    local[,k27ac_bw := fifelse(use_summary,summary_mean,native_mean)]
    measurements[[ch]] <- local
}
signal <- rbindlist(measurements)
widths <- signal[,.(anchors=.N,stored_bp_over_width=sum(summary_bp>width),
                     changed=sum(k27ac_bw!=native_mean),
                     max_abs=max(abs(k27ac_bw-native_mean))),by=.(width,use_summary)]
print(widths)
print(signal[which.max(abs(k27ac_bw-native_mean))])
write_precise(widths,file.path(out,"ac_signal_by_width.tsv"))
write_precise(signal,file.path(out,"ac_signal_arms.tsv.gz"))

# 30j2.3  Assign a single peak, then read both control level and mutant change
# For the old release restore the chrX rows excluded from the 31a analysis.
# In the later release the full start was passed to the BED overlap without
# subtracting one. Compare with a fully converted interval in the last row.
extra <- sheet[seqnames=="chrX"]
all_peaks <- rbind(peaks,extra,fill=TRUE)[order(source_row)]
stopifnot(!anyDuplicated(all_peaks$source_row),all(all_peaks$end-all_peaks$start==400))
query <- GRanges(signal$chrom,IRanges(signal$start+1L,signal$end))
assign_peak <- function(left,right) {
    intervals <- GRanges(all_peaks$seqnames,IRanges(left+1L,right))
    overlap <- findOverlaps(query,intervals)
    hit <- data.table(row=queryHits(overlap),peak=subjectHits(overlap))
    hit[,q := all_peaks$FDR[peak]]
    setorder(hit,row,q,peak)
    best <- hit[,.(peaks=.N,winner=peak[1]),by=row]
    mapped <- best[match(seq_len(nrow(signal)),best$row)]
    mapped[is.na(peaks),peaks:=0L]
    i <- mapped$winner
    data.table(peaks=mapped$peaks,peak_row=all_peaks$source_row[i],
               k27ac_db=all_peaks$Conc_ctrl[i],k27ac_fold=all_peaks$Fold[i])
}
assignments <- list(as_staged=assign_peak(all_peaks$start,all_peaks$end),
                    live=assign_peak(all_peaks$Peak_Start,all_peaks$Peak_End),
                    full_bed=assign_peak(all_peaks$Peak_Start-1L,all_peaks$Peak_End))
versions <- data.table(edition=c("mariner","earlier","earlier_wide","later_lab","finest"),
    choice=c("mariner_vc","historical","historical","lab","finest"),
    peak_rule=c("as_staged","as_staged","full_bed","live","full_bed"))
parts <- list()
for (i in seq_len(nrow(versions))) {
    d <- arms[rule==versions$choice[i]]
    loc <- signal[d,on=keys,which=TRUE]
    stopifnot(!anyNA(loc),length(loc)==nrow(d))
    matched <- assignments[[versions$peak_rule[i]]][loc]
    parts[[i]] <- cbind(d,matched,signal[loc,.(k27ac_bw,native_mean,use_summary)])
    parts[[i]][,edition := versions$edition[i]]
}
joined <- rbindlist(parts)
print(joined[,.(ends=.N,unassigned=sum(!peaks),several=sum(peaks>1L),
                 matched=sum(peaks>0L),chrX=sum(chrom=="chrX"&peaks>0L)),by=edition])
print(joined[edition=="mariner" & chrom=="chrX" & peaks>0L][1])
write_precise(joined,file.path(out,"ac_grade_input.tsv.gz"))
cat("Saved five paired measurements and native control signals in",out,"\n")
