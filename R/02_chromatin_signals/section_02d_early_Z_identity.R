# 02_chromatin_signals/section_02d_early_Z_identity.R
# How can we test a possible antibody exchange without relabeling the source files?
# Unit: one recorded chromatin library, identified by its immutable track ID.
# Inputs: 02a track roster and 63p reciprocal H2A.Zac and H2A.Zub profile evidence.
# Outputs: 02_chromatin_signals/identity/{exchange,exclude,assignments}.tsv
# Working directory: research/R
# Rscript 02_chromatin_signals/section_02d_early_Z_identity.R

suppressPackageStartupMessages(library(dplyr))
tables <- "02_chromatin_signals/tables"
identity_dir <- "02_chromatin_signals/identity"
dir.create(identity_dir,recursive=TRUE,showWarnings=FALSE)
tracks <- read.delim(file.path(tables,"chromatin_tracks.tsv"),na.strings=NULL)
suspect <- c("early_zac_mut_all_3","early_zub_mut_all_2")
marks <- c("zac","zub")
data.table::setDTthreads(1L)

# 1. Two early mutant tracks resemble the other antibody in independent
# genome-wide comparisons. The profiles cannot establish donor identity.
# Keep replicate numbers as file labels. Do not infer a new pairing.
i <- match(suspect,tracks$track)
stopifnot(!anyDuplicated(tracks$track),!anyNA(i),all(tracks$stage[i]=="early"),
          all(tracks$condition[i]=="mut"),all(tracks$mark[i]==marks),all(tracks$role[i]=="primary"))
print(tracks[i,c("track","mark","condition","replicate","relative")])

# 2. Compare simple exchange and omission with the recorded labels.
# The physical measurements and names used to look up data stay fixed.
exchange <- tracks
exchange$mark[i] <- rev(marks)
exclude <- tracks[-i, ]
evidence <- tracks %>% filter(stage=="early",mark %in% marks,role=="primary") %>%
  transmute(track,condition,replicate,recorded=mark,
     exchange=exchange$mark[match(track,exchange$track)],
     exclude=exclude$mark[match(track,exclude$track)])
print(evidence)
for (label in c("exchange","exclude")) {
  roster <- if (label=="exchange") exchange else exclude
  subset <- filter(roster,stage=="early",mark %in% marks,role=="primary")
  print(count(subset,mark,condition))
  data.table::fwrite(roster,file.path(identity_dir,paste0(label,".tsv")),sep="\t")
}
data.table::fwrite(evidence,file.path(identity_dir,"assignments.tsv"),sep="\t",na="NA")
cat("Saved separate mark assignments in",identity_dir,"\n")
