# 46_ring_dna/section_46b_fragment_sources.R
# Which paired-end preparations support each chromatin comparison?
# Unit: one paired fragment file and its biological sample.
# Inputs: 20a SRA metadata and lab BAM definitions, retained fragment files.
# Output: 46_ring_dna/tables/library_sources.tsv
# Working directory: research/R
# Rscript 46_ring_dna/section_46b_fragment_sources.R

suppressPackageStartupMessages(library(dplyr))
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
tables <- "46_ring_dna/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
public <- read.delim("20_fragments/tables/public_metadata.tsv",na.strings="NA")
local <- read.delim("20_fragments/tables/local_bams.tsv",na.strings="NA")
labels <- c(H3K27ac_early="ac12",H3K27ac_late="ac",ATAC_late="atac",H3K27me3_early="k27_12",
            H3K27me3_late="k27",H3K4me3_late="k4",H3K27me1_late="me1")
data.table::setDTthreads(2)

# 1. Assign libraries by accession. Keep the distinct names used by the
# public files and the lab BAMs. Early acetylation and adult ATAC use the
# local alignments. The two H3K27me3 sets come from the Polycomb work.
external <- public %>%
  mutate(assay=sub("_(control|mutant)$","",xml_title)) %>%
  filter(assay %in% names(labels)) %>%
  transmute(sample=run_accession,name=public_name,assay,mark=unname(labels[assay]),
            stage=if_else(endsWith(assay,"_early"),"P12","adult"),collection=collection_date,
            gt=if_else(endsWith(xml_title,"_mutant"),"mut","ctrl"),age,sex,assembly="lab",
            set=if_else(mark=="me1","me1","base"),
            file=case_when(mark %in% c("ac12","atac") ~ file.path(retained,"fragments/original",paste0(name,".parquet")),
              mark=="k27_12" ~ file.path(retained,"polycomb/bam_fragments",paste0(name,".parquet")),
              mark=="k27" ~ file.path(retained,"polycomb/fragments",paste0(sample,".parquet")),
              TRUE ~ file.path(retained,"fragments",paste0(sample,".parquet"))))

# 2. The extra RING1B pair comes from an earlier batch, with uncertain
# donor independence. Keep it separate from the three main pairs.
ring <- local %>% filter(assay=="Ring1B") %>%
  transmute(sample,name=sample,assay=if_else(role=="primary","ring","ring_extra"),
            mark=assay,stage="adult",collection=role,gt,age=NA_character_,sex=NA_character_,
            assembly="lab",set="base",file=file.path(retained,"polycomb/bam_fragments",paste0(sample,".parquet")))
libraries <- bind_rows(external,ring) %>%
  mutate(included=sample!="SRR37101533",priority=case_when(mark=="k4"~1L,mark=="ring"~2L,
                               mark=="ring_extra"~3L,mark=="atac"~4L,TRUE~5L)) %>%
  arrange(set,priority,mark,sample) %>% select(-priority)
print(count(libraries,assay,gt,included))
print(filter(libraries,!included))
if (any(!file.exists(libraries$file))) {
  print(filter(libraries,!file.exists(file)))
  stop("Missing paired fragments")
}
balanced <- libraries %>% filter(included) %>% group_by(mark,collection) %>%
  summarise(ctrl=sum(gt=="ctrl"),mut=sum(gt=="mut"),.groups="drop")
stopifnot(!anyDuplicated(libraries$sample),all(balanced$ctrl==balanced$mut))
data.table::fwrite(libraries,file.path(tables,"library_sources.tsv"),sep="\t",na="NA")
cat("Saved",nrow(libraries),"file and sample associations in",tables,"\n")
