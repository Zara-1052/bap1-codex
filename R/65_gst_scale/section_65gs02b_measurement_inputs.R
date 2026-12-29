# 65_gst_scale/section_65gs02b_measurement_inputs.R
# Which adult and young samples supplied each independent GST measurement?
# Unit    A library or pooled track submitted to one measurement
# Inputs  65ga01 library key, individual and pooled BigWig paths, 65gs02 BEDs
# Outputs 65_gst_scale/tables/{aligned_read_inputs,gene_track_inputs}.tsv
# From research/R in mariner_env run   Rscript 65_gst_scale/section_65gs02b_measurement_inputs.R

source("65_gst_runs/input_tables.R")
library_key <- gst_libraries()
available_tracks <- read_gst("normalization_files.tsv")
beds <- file.path(scale_tables,"bed")
pooled_dir <- file.path(repositories,"sdsc/bigwigs")

# 1. Recreate the two lists used for alignment counts. Adult libraries
# include the July pools and the two held-out April libraries. Windows
# use all ages, and the independent gene-body check uses adults only.
adult <- subset(library_key,stage == "adult")
inputs <- rbind(data.frame(measure = "gene_body",adult[c("track","bam")],
                           bed = "genes4.bed"),
                data.frame(measure = "window",library_key[c("track","bam")],
                           bed = "win_all_id.sorted.bed"))
stopifnot(!anyDuplicated(inputs[c("measure","track")]),
          all(file.exists(file.path(beds,inputs$bed))))
print(with(library_key,table(stage,genotype)))
print(head(inputs[c("measure","track","bed")]))
readr::write_tsv(inputs,file.path(scale_tables,"aligned_read_inputs.tsv"))

# 2. Alternate the percentile-normalized track and the original signal
# for each adult sample. A second BigWig in the percentile analysis
# supplies the ratio on chromosome 1. The original RPKM and pooled
# analyses do not use that optional denominator.
one_library <- function(id) {
  x <- adult[adult$track == id, ]
  stopifnot(nrow(x) == 1L)
  data.frame(label = paste0(id,c("__rnorm","__norm")),source_track = id,
             input = c(x$rnorm_bw,x$norm_bw),ratio_input = c(x$norm_bw,NA_character_))
}
example <- one_library("adult_gst_ctrl_250917_1")
print(example)
individual <- do.call(rbind,lapply(adult$track,one_library))
pooled <- data.frame(label = c("pooled_ctrl","pooled_mut"),
                     source_track = c("pooled_MeCP2Ctrl","pooled_MeCP2Mut"),
                     input = file.path(pooled_dir,c("MeCP2Ctrl.bw","MeCP2Mut.bw")),
                     ratio_input = NA_character_)
tracks <- rbind(individual,pooled)
tracks$name <- ifelse(startsWith(tracks$label,"pooled_"),tracks$source_track,tracks$label)
tracks$measurement_path <- available_tracks$path[match(tracks$name,available_tracks$name)]
stopifnot(!anyNA(tracks$measurement_path),!anyDuplicated(tracks$name),
          all(tracks$input[seq_len(nrow(individual))] == individual$input),
          all(individual$input == head(tracks$measurement_path,nrow(individual))))
readr::write_tsv(tracks,file.path(scale_tables,"gene_track_inputs.tsv"))
cat(nrow(inputs),"library measurements and",nrow(tracks),"gene-track inputs saved in",scale_tables,"\n")
