# 24_scale/section_24d_quiet_windows.R
# Which quiet windows can stand in for regions outside adult H3K27me3?
# Unit: an autosomal BED row or a 55-bin candidate on the 50 bp grid.
# Inputs: 22a labels, late and control H3K27me3 BED, UCSC coding genes,
# full-width H2AK119ub territories and the laboratory's per-sample peaks.
# Outputs: tables/trace/regions.rds, the full candidate list, the draw
# with fractions, region eligibility and the overlap and readability checks.
# Working directory: research/R
# Rscript 24_scale/section_24d_quiet_windows.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
out <- file.path(peak_result_dir("24_scale","tables"),"trace")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
labels <- file.path(overlay_root,"labels")
workdir <- "/data2/rs_256/workdir"
subtracted <- file.path(workdir,"Func_annotation_v2/subtracted_bedfiles")
epi <- file.path(subtracted,"consensus/Epi")
ub_dir <- file.path(repos,"early-modality/data/PI/adult")
gene_list <- "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed"
late <- file.path(workdir,"DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed")
fullwidth <- file.path(ub_dir,paste0("K119ub_fullpeak_",c("up","down","invariant"),".bed"))
blacklists <- c(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"),
                file.path(workdir,"Func_annotation_v2/250123blacklist.bed"))
width_bins <- 55L
n_draw <- 15000L
seed <- 20261219L

# 24d.1  How much territory do we count more than once? ----
# Keep exact duplicates until after summing tracks. The region analysis
# removes exact duplicates but still counts overlaps in both regions.
regions <- list(me3late=read_bed(late),me3ctrl=read_bed(file.path(epi,"K27me3_ctrl.bed")),
                pcgenes=read_bed(gene_list))
ub_tests <- rbindlist(lapply(fullwidth,full_peak_bed))
overlap_totals <- function(d) {
  ordered <- unique(d)[order(chrom,start,end)]
  ordered[,prior_end:=shift(cummax(end),fill=0L),by=chrom]
  data.table(n=nrow(d),duplicates=nrow(d)-nrow(ordered),
             overlap_earlier=ordered[,sum(start<prior_end)],bp=ordered[,sum(end-start)],
             union_bp=ordered[,sum(pmax(end-pmax(start,prior_end),0L))])
}
overlaps <- rbindlist(lapply(c(regions,list(ub_tests=ub_tests)),overlap_totals),idcol="set")
overlaps[,redundancy:=(bp-union_bp)/bp]
print(overlaps)
write_precise(overlaps,file.path(out,"overlap_totals.tsv"))
cat("Median late H3K27me3 region width in bp",median(regions$me3late$end-regions$me3late$start),"\n")

# 24d.2  Lay out nonoverlapping 2,750 bp tiles from the first bin of each chromosome ----
# Every tile bin must be quiet or unreadable. At least half of the bins
# must be quiet. Apply neither the later 5 kb mutant-peak filter nor the
# specific-loss analysis's two blacklists at this stage.
per_chr <- lapply(mouse_autosomes,function(chr) {
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  n <- length(lab) %/% width_bins
  tile <- matrix(lab[seq_len(n*width_bins)],nrow=width_bins)
  quiet <- tile <= 1L
  f_quiet <- colMeans(quiet)
  valid <- colSums(quiet | tile==7L)==width_bins & f_quiet >= .5
  bins0 <- (which(valid)-1L)*width_bins
  data.table(chrom=chr,start=bins0*50L,end=(bins0+width_bins)*50L,
             frac_genic=colMeans(tile==1L)[valid],frac_quiet_readable=f_quiet[valid])
})
candidates <- rbindlist(per_chr)
# Draw whole tiles, uniformly without replacement. Preserve the archived
# generator's sampling primitive. Its positions start at zero.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
indices0 <- array_from_file(rng$choice(nrow(candidates),size=n_draw,replace=FALSE))
candidates[,selected:=FALSE]
candidates[indices0+1L,selected:=TRUE]
draw <- candidates[selected==TRUE,!c("selected")]
stopifnot(nrow(draw)==n_draw)
print(draw[,.(n=.N,genic=mean(frac_genic),quiet=mean(frac_quiet_readable))])
cat(nrow(candidates),"eligible windows\n")
saveRDS(candidates,file.path(out,"quiet_candidates.rds"))
write_precise(draw,file.path(out,"quietwin_regions.tsv.gz"))
regions$quietwin <- draw[,.(chrom,start,end)]
saveRDS(regions,file.path(out,"regions.rds"))

# 24d.3  Keep the information needed to tell two exclusions apart ----
# The strict filter drops sites within 5 kb of any of three peak families.
# Of those, the H2AK119ub family reuses the outcome libraries. Control-only
# calls from the newer collections were *absent* from this original filter.
epi_set <- function(stems) file.path(epi,paste0(stems,".bed"))
families <- list(
  ub_outcome=c(epi_set(c("K119ub_mut","K119ub_mut_v3","K119ub_consensus","K119ub_consensus_v3")),fullwidth),
  other_marks=epi_set(as.vector(outer(c("K27me3","K27ac","K4me3","ATAC"),
                                       c("_mut","_consensus"),paste0))),
  ring1b=epi_set(c("adult_mut_Ring1B","adult_consensus_Ring1B")),
  ctrl_extra=epi_set(c("K119ub_ctrl_v3","adult_ctrl_Ring1B")))
# Include the July filenames with hyphens. Derive each selection-date
# filter separately so its test libraries cannot determine the filter.
adult_peaks <- list.files(subtracted,pattern="^(230927|240103|240725|250514).*H2AK119ub.*subtracted.bed$",
                          full.names=TRUE)
mutants <- adult_peaks[grepl("_mut|-mut-",basename(adult_peaks))]
stopifnot(length(mutants)==6L,length(adult_peaks)==12L)
by_date <- split(mutants,paste0("mut_",substr(basename(mutants),1,6)))
families <- c(families,by_date)
peak_sources <- rbindlist(lapply(families,function(paths) data.table(path=paths)),idcol="family")
fwrite(peak_sources,file.path(out,"peak_sources.tsv"),sep="\t")
by_family <- lapply(families,function(paths) rbindlist(lapply(paths,function(p) {
  if (p %in% fullwidth) full_peak_bed(p) else read_bed(p)
})))
excluded <- rbindlist(lapply(blacklists,read_bed))

# Apply the 5 kb rule to whole covered bins. For bin-aligned quiet tiles
# this is also the direct BED overlap with [start-5000,end+5000).
nearby <- function(query,peaks) {
  peaks <- peaks[order(start)]
  n_before <- findInterval(query$b1*50L + 5000L,peaks$start,left.open=TRUE)
  latest_end <- c(0L,cummax(peaks$end))[n_before+1L]
  n_before>0L & latest_end>query$b0*50L-5000L
}
span_sum <- function(x,query) {
  prefix <- c(0,cumsum(x))
  prefix[pmin(query$b1,length(x))+1L]-prefix[query$b0+1L]
}
all_rows <- rbindlist(regions,idcol="set")
all_rows[,index:=seq_len(.N),by=set]
all_rows[,c("b0","b1"):=list(start%/%50L,(end-1L)%/%50L+1L)]
all_rows[,nb:=b1-b0]
annotation <- run_counts <- list()
for (chr in mouse_autosomes) {
  x <- readRDS(file.path(labels,paste0(chr,".rds")))
  r <- all_rows[chrom==chr]
  r[,readable:=span_sum(x$lab!=7L,r)]
  r[,nonN:=span_sum(x$rf,r)]
  for (j in 1:3) r[,(overlay_names[j+1L]):=span_sum(x$ovl==j,r)>0]
  for (family in names(by_family))
    r[,(family):=nearby(r,by_family[[family]][chrom==chr])]
  annotation[[chr]] <- r

  # The quiet-run audit separately excludes Cre and blacklist intervals.
  # Joining across unreadable bins changes both the number and the unit.
  clean <- !overlap_bins(excluded[chrom==chr],length(x$lab))
  quiet <- x$lab<=1L
  q <- quiet & clean
  allowed <- q | (x$lab==7L & clean)
  id <- cumsum(allowed & !shift(allowed,fill=FALSE))
  run_counts[[chr]] <- data.table(chrom=chr,quiet=sum(quiet),nonN=sum(x$rf[quiet]),
    clean_quiet=sum(q),n_runs=sum(q & !shift(q,fill=FALSE)),joined_runs=uniqueN(id[q]))
}
eligible <- rbindlist(annotation)[order(set,index)]
eligible[,c("near_other","tested"):=list(other_marks|ring1b,up|down|invariant)]
eligible[,strict5:=!(ub_outcome|near_other)]
eligible[,duplicate:=duplicated(eligible,by=c("set","chrom","start","end"))]
print(eligible[,.(rows=.N,unique=sum(!duplicate),mean_nonN=mean(nonN/nb),
                 median_nonN=median(nonN/nb),strict=sum(strict5),near_ub=sum(ub_outcome)),by=set])
runs <- rbindlist(run_counts)
print(runs[,.(bins=sum(quiet),mean_rf=sum(nonN)/sum(quiet),n_runs=sum(n_runs),
              mean_bp=sum(clean_quiet)*50/sum(n_runs),joined=sum(joined_runs))])
write_precise(runs,file.path(out,"quiet_runs.tsv"))
saveRDS(eligible,file.path(out,"eligibility.rds"))
cat("Saved selected and excluded windows with all peak families in",out,"\n")
