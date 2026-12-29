# 29_polycomb/anchor_regions.R
# All computational coordinates use zero-based half-open intervals.
# The directly read laboratory DiffBind reports are one-based inclusive.
source("29_coding/gene_regions.R")
source("shared/measurements.R")
heldout <- c("chr3","chr7","chr11","chr15","chr19")
anchor_paths <- function() {
  lab <- Sys.getenv("LAB_2","/data2/rs_256")
  root <- file.path(lab,"workdir/DPA")
  reference <- file.path(root,"consensus_peaksets")
  consensus <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
  peaks <- file.path(consensus,"Epi")
  unique_file <- function(path,par) {
    names <- list.files(file.path(root,path),pattern=par,full.names=TRUE)
    if (length(names)!=1L) stop("Expected one laboratory file at ",path)
    names
  }
  previous <- function(folder)
    unique_file(file.path("in_K27ac",folder),"^[A-Z].*diffbind_results[.]txt$")
  c(paper=file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"astra-sources/research/bap1-paper.md"),
    me3ac=previous("K27me3_inK27ac_Bap1_adult"),acac=previous("K27ac_inK27ac_Bap1_adult"),
    atacac=previous("ATAC_inK27ac_Bap1"),
    dbme3_up=file.path(consensus,"adult_DPA/default_summits/adult_K27me3_up.bed"),
    dbme3_down=file.path(consensus,"adult_DPA/default_summits/adult_K27me3_down.bed"),
    dbme3=unique_file("fin_forfigures/H3K27me3_adult_BAP1","^[A-Z].*diffbind_results[.]txt$"),
    me3samples=file.path(root,"samplesheets/K27me3samples_instance_peaksonly.csv"),
    dbr=file.path(root,"diffbind_peaklist_summits_false.R"),
    dbap=file.path(root,"ap_ml_diffbind_peaklist_summits_false.R"),
    normal_ac=file.path(reference,"220310index25H3K27acLatePeakRegions_subtracted.bed"),
    normal_me3=file.path(reference,"220310index29H3K27me3LatePeakRegions_subtracted.bed"),
    P60_ac=file.path(reference,"P60_ctrl_K27ac.bed"),P60_me3=file.path(reference,"P60_ctrl_K27me3.bed"),
    epi_ac=file.path(peaks,"K27ac_ctrl.bed"),epi_me3=file.path(peaks,"K27me3_ctrl.bed"),
    epi_ac_mut=file.path(peaks,"K27ac_mut.bed"),epi_me3_mut=file.path(peaks,"K27me3_mut.bed"),
    epi_ac_union=file.path(peaks,"K27ac_consensus.bed"),epi_me3_union=file.path(peaks,"K27me3_consensus.bed"),
    P12_ac=file.path(consensus,"P12/P12_K27ac_ctrl.bed"),P12_me3=file.path(consensus,"P12/P12_K27me3_ctrl.bed"))
}
# Test for the two historical blacklist types first. Exclude assembly
# gaps in the wider windows only where explicitly required.
overlap_flags <- function(x,masks) {
  cre <- touching(x,masks$cre_mask)>0L
  artifact <- touching(x,masks$merged)>0L
  data.table(cre,artifact,clean= !cre & !artifact)
}
clear_of_masks <- function(x,masks) overlap_flags(x,masks)$clean & touching(x,masks$gap)==0L
centered_region <- function(x,radius) {
  data.table(chrom=x$chrom,start=x$center-radius,end=x$center+radius+1L)
}
primary_tracks <- function(mark_name,genotype,age="adult") {
  samples <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
  samples[mark==mark_name & condition==genotype & stage==age & role %in% c("primary","reference"),track]
}
# Read each chromosome only once for a given mark. No threshold on
# coverage. Partial 50 bp steps contribute in proportion to overlap.
signal_at <- function(x,track,bins) {
  result <- numeric(nrow(x))
  for (chr in unique(x$chrom)) {
    rows <- which(x$chrom==chr)
    coverage <- read_track(chr,track,bins)
    result[rows] <- signal_mean(coverage,x$start[rows],x$end[rows])
  }
  result
}
