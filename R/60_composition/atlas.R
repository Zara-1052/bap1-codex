# 60_composition/atlas.R
# Input locations and cell-class definitions shared by 60a–d.
# From research/R in mariner_env run   Rscript 60_composition/section_60a_reference_nuclei.R

source("shared/formats.R")
geo <- "/data2/codex/work/downloads/atlas"
cell_annotation <- "/data2/codex/repos/mariner_hi-c/biomodal/non_cg_analysis/comparison/41586_2023_6805_MOESM5_ESM.csv"
retained_allc <- "/data2/codex/work/retained/atlas"
raw_allc <- Sys.getenv("ATLAS_ALLC","/data2/codex/work/scratch/atlas")
genome <- "/data2/codex/work/reference_data/mm10.fa"
autosomes <- paste0("chr",1:19)
regions <- c("14B","15B","16A","17A","18A")
selection <- data.frame(
  Subclass = c("CB Granule Glut","CBX Purkinje Gaba","CBX Golgi Gly-Gaba","CBX MLI Megf11 Gaba",
    "Bergmann NN","Oligo NN","CB PLI Gly-Gaba","CBX MLI Cdh22 Gaba","VLMC NN","OPC NN","Astro-NT NN","Endo NN"),
  category = c("Granule","Purkinje","Golgi","MLI","Bergmann","Oligo","PLI","MLI_Cdh22","VLMC","OPC","Astro","Endo"),
  wanted = c(96L,40L,40L,40L,40L,40L,24L,24L,20L,10L,10L,7L))
cell_types <- selection$category
granule_regions <- paste0("Granule_",regions)
granule_groups <- paste0("Granule_group",0:2)
categories <- c(cell_types,granule_regions,granule_groups)
hash_file <- function(path) digest::digest(file = path,algo = "sha256")

# A public file is decoded from a retained raw ALLC when available. For
# released files, use the earliest available compact cytosine table.
cell_path <- function(acc) file.path("60_composition/parsed",paste0(acc,".rds"))
read_cell <- function(acc) {
  if (file.exists(cell_path(acc))) return(readRDS(cell_path(acc))$sites)
  read_parquet(file.path(retained_allc,paste0(acc,".parquet")))
}

# ctx 0,1,2,3 indicates plus CG, plus CAC, minus CG and minus CAC.
# For a reverse-strand record the plus-strand genomic word ends at pos.
reference_match <- function(pos,ctx,sequence) {
  word <- c("CG","CAC","CG","GTG")[ctx+1L]
  n <- nchar(word)
  left <- pos+1L-ifelse(ctx >= 2L,n-1L,0L)
  stopifnot(all(left >= 1L),all(left+n-1L <= length(sequence)))
  view <- Biostrings::Views(sequence,start = left,width = n)
  as.character(view) == word
}
