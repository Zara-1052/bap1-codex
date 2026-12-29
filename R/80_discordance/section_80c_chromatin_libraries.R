# 80_discordance/section_80c_chromatin_libraries.R
# Which measurements are counts and which are pre-normalized signals?
# Unit: a library or track used for genomic profiles.
# Inputs: 22d/g totals, 46c fragments and the complete 02a–b grid.
# Outputs: 80_discordance/tables/{marks.tsv,mark_selection.tsv}
# Working directory: research/R
# Rscript 80_discordance/section_80c_chromatin_libraries.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "80_discordance/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
base <- file.path(work,"retained")
signal_folder <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
temporal <- read.delim("22_ubiquitin/tables/temporal/libraries.tsv")
identity <- read.delim("22_ubiquitin/tables/library_key.tsv")
fragments <- read.delim("46_ring_dna/tables/fragment_counts.tsv")
tracks <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
extra_marks <- c("k4","k27","k27_12","ring","atac")
other_tracks <- c("z","gst","k36me3")
drop_atac <- c("ATACmut1","ATACctrl1")

# 1. H2AK119ub and H3K27ac have totals derived on the readable
# chromatin mask. Keep the original file identity for checking
# early read-1 quality separately from the paired-quality analysis.
core <- left_join(temporal,select(identity,name,srr,input),by="name",relationship="one-to-one") %>%
  transmute(name,stage=age,mark,gt=genotype,collection=as.character(date),kind="count",
        readable_total,main=TRUE,expected=NA_character_,
        file=ifelse(input=="lab_bam",file.path(base,"opus/fragments",paste0(name,".parquet")),
                    file.path(base,"fragments",paste0(srr,".parquet"))))
stopifnot(all(core$gt %in% c("ctrl","mut")),all(core$readable_total>0L))
print(head(core[c("name","collection","readable_total")]))

# 2. Additional chromatin measurements enter from the original
# endpoint tables identified in 46. Recalculate the midpoint for
# this study. The two ATAC index-1 libraries are sensitivity inputs.
more <- fragments %>% filter(mark %in% extra_marks,included) %>%
  transmute(name,stage,mark=ifelse(mark=="k27_12","k27",mark),gt,collection=as.character(collection),
            kind="count",readable_total=NA_real_,main=!name %in% drop_atac,expected=source,file)
# 3. The remaining assays use mean 50 bp signal, including the
# H3K36me2 sensitivity pair. Do not assign them a fragment denominator.
signals <- tracks %>% filter(stage=="adult",mark=="k36me2" | (mark %in% other_tracks & role=="primary")) %>%
    transmute(name=track,stage,mark,gt=condition,collection=as.character(batch),kind="track",
        readable_total=NA_real_,main=role!="sensitivity",expected=NA_character_,
        file=file.path("02_chromatin_signals/bins",paste0(name,".h5")))
all <- bind_rows(core,more,signals)
# Save the project-relative grid path. A fresh 02b grid can be placed
# on a separate volume via BAP1_BINS without changing the sample key.
source_paths <- ifelse(all$kind=="track",file.path(signal_folder,basename(all$file)),all$file)
bad <- all[!file.exists(source_paths) | is.na(all$gt), ]
if (nrow(bad)) {print(head(bad));stop("Missing library input")}
stopifnot(!anyDuplicated(all$name),all(all$gt %in% c("ctrl","mut")))
design <- all %>% count(kind,stage,mark,main,gt)
print(design)
write_precise(all,file.path(tables,"marks.tsv"))
write_precise(design,file.path(tables,"mark_selection.tsv"))
cat(nrow(all),"measurements with",sum(all$main),"in the primary comparisons\n")
