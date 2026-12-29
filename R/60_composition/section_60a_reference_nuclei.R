# 60_composition/section_60a_reference_nuclei.R
# Which adult cerebellar nuclei are available for a mature cell-type comparison?
# Unit    A published nucleus with a single GEO ALLC accession and dissection
# Inputs  Local GSE213262 series and SOFT files and the published supplementary CSV on EC2
# Outputs 60_composition/tables/atlas_series.tsv, CB_cells.tsv.gz, reference_manifest.tsv and selection order
# From research/R in mariner_env run   Rscript 60_composition/section_60a_reference_nuclei.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/atlas.R")
out <- "60_composition/tables"
dir.create(out,showWarnings = FALSE,recursive = TRUE)
study <- "GSE213262"
seed <- 614103L

# 60a.1  Recover the series that include a cerebellar dissection
# Read the retained metadata responses in the parent series' original order.
# Titles can contain more than one dissection, including adjacent regions.
series_path <- function(accession) file.path(geo,paste0(accession,"_self.txt"))
parent <- readLines(series_path(study))
entries <- grep("^!Series_overall_design = GSE[0-9]+",parent,value = TRUE)
accessions <- sub("^!Series_overall_design = (GSE[0-9]+).*","\\1",entries)
stopifnot(length(accessions) == 60L,!anyDuplicated(accessions))
describe_series <- function(accession) {
  record <- readLines(series_path(accession))
  title <- sub("^!Series_title = ","",grep("^!Series_title = ",record,value = TRUE))
  stopifnot(length(title) == 1)
  pattern <- paste0("\\b(",paste(regions,collapse = "|"),")\\b")
  names <- regmatches(title,gregexpr(pattern,title,perl = TRUE))[[1]]
  data.frame(series = accession,title,CB_regions = paste(names,collapse = ","),
             n_samples = sum(grepl("!Series_sample_id",record,fixed = TRUE)))
}
series <- bind_rows(lapply(accessions,describe_series))
relevant <- filter(series,nzchar(CB_regions))
print(relevant[c("series","CB_regions","n_samples")])
readr::write_tsv(series,file.path(out,"atlas_series.tsv"),num_threads = 1)

# 60a.2  Attach the sample title, cemba_id and one ALLC file to each GSM
# A section beginning with ^ ends the preceding sample. Keep a record of
# cells in related dissections even when they never enter the lab comparison.
family_path <- function(accession) file.path(geo,paste0(accession,"_family.soft.gz"))
sample_records <- function(accession) {
  connection <- gzfile(family_path(accession),"rt")
  on.exit(close(connection))
  text <- readLines(connection,warn = FALSE)
  label <- startsWith(text,"^")
  sections <- cumsum(label)
  samples <- startsWith(text,"^SAMPLE = ")
  sample_id <- sub("^\\^SAMPLE = ","",text[samples])
  id <- sections[samples]
  field <- function(pattern,prefix) {
    i <- grep(pattern,text,perl = TRUE)
    i <- i[sections[i] %in% id]
    if (anyDuplicated(sections[i])) stop("Multiple fields in ",accession," for ",pattern)
    sub(prefix,"",text[i][match(id,sections[i])])
  }
  title <- field("^!Sample_title = ","^!Sample_title = ")
  region <- field("^!Sample_characteristics_ch1.* = cemba_id:","^.* = cemba_id: *")
  url <- field("^!Sample_supplementary_file.*\\.tsv\\.gz$","^.* = ")
  stopifnot(all(grepl("allc",url,ignore.case = TRUE)))
  data.frame(acc = sample_id,series = accession,cell = title,region,
             url = sub("^ftp://ftp.ncbi","https://ftp.ncbi",url))
}
metadata <- bind_rows(lapply(relevant$series,sample_records))
stopifnot(!anyDuplicated(metadata$acc),!anyDuplicated(metadata$cell))
annotation <- data.table::fread(cell_annotation,data.table = FALSE,nThread = 1)
cerebellum <- filter(annotation,MajorRegion == "CB")
unlinked <- anti_join(cerebellum,metadata,by = "cell")
cells <- cerebellum %>% left_join(metadata,by = "cell",relationship = "one-to-one")
stopifnot(nrow(cells) == 12291L,!anyDuplicated(cells$cell),mean(!is.na(cells$url)) > .95,
          all(cells$CEMBARegion == cells$region,na.rm = TRUE),all(cells$PassBasicQC),all(cells$Technology == "snmC-seq3"))
print(count(cells,CEMBARegion,linked = !is.na(url)))
readr::write_tsv(cells,file.path(out,"CB_cells.tsv.gz"),num_threads = 1)
readr::write_tsv(unlinked,file.path(out,"unlinked_cells.tsv"),num_threads = 1)

# 60a.3  Assign whole preparations to disjoint reference halves
# Alternate sorted sample labels within dissection. Several preparations
# may include material from the same animals.
preparations <- cells %>% distinct(Sample,CEMBARegion) %>% arrange(CEMBARegion,Sample) %>%
  group_by(CEMBARegion) %>% mutate(half = (row_number()-1L) %% 2L) %>% ungroup()
print(preparations)
assigned <- left_join(cells,preparations,by = c("Sample","CEMBARegion"),relationship = "many-to-one")
stopifnot(n_distinct(assigned$Sample) == nrow(preparations))

# 60a.4  Sample across plates and halves before measuring any target
# PCG64 supplies a random priority for all cerebellar annotations, including
# subclasses with no quota. Preserve this order before selecting each class.
np <- reticulate::import("numpy",convert = FALSE)
assigned$rnd <- array_from_file(np$random$default_rng(seed)$random(nrow(assigned)))
ranked <- assigned %>% left_join(selection,by = "Subclass",relationship = "many-to-one") %>%
  arrange(rnd) %>% group_by(Subclass,Sample) %>% mutate(sample_index = row_number()-1L) %>%
  ungroup() %>% arrange(sample_index,rnd) %>% group_by(Subclass,half) %>% mutate(split_index = row_number()-1L) %>%
  ungroup() %>% arrange(split_index,rnd) %>% group_by(Subclass) %>% mutate(within_type = row_number()-1L) %>%
  ungroup() %>% mutate(chosen = !is.na(wanted) & within_type < wanted)
manifest <- ranked %>% filter(chosen) %>% arrange(within_type,category) %>%
  select(all_of(names(cells)),half,rnd,sample_index,split_index,category,within_type)
stopifnot(!anyDuplicated(manifest$acc),!anyDuplicated(manifest$cell),
          all(startsWith(manifest$url,"https://ftp.ncbi.nlm.nih.gov/geo/samples/")),
          all(as.integer(table(factor(manifest$category,levels = cell_types))) == selection$wanted))
print(with(manifest,table(category,half)))
readr::write_tsv(manifest,file.path(out,"reference_manifest.tsv"),num_threads = 1)
readr::write_tsv(ranked %>% select(cell,acc,Subclass,Sample,CEMBARegion,half,rnd,sample_index,split_index,within_type,
                                  category,wanted,chosen),file.path(out,"selection_order.tsv.gz"),num_threads = 1)
sources <- c(cell_annotation,series_path(study),series_path(accessions),family_path(relevant$series))
files <- data.frame(path = sources,bytes = file.size(sources),sha256 = unname(vapply(sources,hash_file,character(1))))
readr::write_tsv(files,file.path(out,"atlas_inputs.tsv"),num_threads = 1)
cat("Saved",nrow(manifest),"selected nuclei and",nrow(ranked)-nrow(manifest),"other cell identities in",out,"\n")
