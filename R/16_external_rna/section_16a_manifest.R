# 16_external_rna/section_16a_manifest.R
# Which Zhao libraries form the available sorted-nucleus and TRAP comparisons?
# Unit    One public RNA sequencing run, keyed to a unique BioSample
# Inputs  Chapter 37 GSE339044 GEO/ENA run table and four original SRA XML files
# Outputs 16_external_rna/tables/sample_manifest*.tsv and retained_alignments.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16a_manifest.R

suppressPackageStartupMessages({library(dplyr);library(xml2)})
external_runs <- "37_nuclear/tables/external_runs.tsv.gz"
sources <- "../investigations/perturbation_rna/results"
out <- "16_external_rna/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,paste0(name,".tsv")),na = "",num_threads = 1)
  cat(name,nrow(x),"rows\n")
}

# 16a.1  Do not pool FANS with ribosome-associated RNA
# Parse experiment labels from titles before reading a single Bap1 effect.
# There are distinct TRAP background samples as well as GFP-IP samples.
runs <- data.table::fread(external_runs,sep = "\t",check.names = FALSE,nThread = 1,data.table = FALSE) %>%
  filter(series == "GSE339044")
stopifnot(all(grepl(", rep[0-9]+$",runs$title)),!anyDuplicated(runs$run_accession),
          !anyDuplicated(runs$sample_accession))
experiment <- sub("^[^,]+, ([^,]+),.*$","\\1",runs$title)
fans <- grepl(", FANS, IVE+day8,",runs$title,fixed = TRUE)
trap <- grepl(", syncTRAP, IVE+day8, rep",runs$title,fixed = TRUE)
cd1 <- grepl(", syncTRAP, IVE+day",runs$title,fixed = TRUE) & grepl(", CD1-P",runs$title,fixed = TRUE)
stopifnot(all(grepl(", ctrl,",runs$title[cd1],fixed = TRUE)))
treatments <- c("ctrl" = "ctrl","etv1 KD" = "etv1","top1-2b KD" = "top1_2b",
                "slc8a1 eKD" = "slc8a1","brd4 KD" = "brd4")
labeled <- runs %>% mutate(
  assay = case_when(fans ~ "FANS",trap ~ "TRAP_KD",cd1 ~ "TRAP_CD1",TRUE ~ "other"),
  condition = case_when(fans | trap ~ unname(treatments[experiment]),cd1 ~ ifelse(grepl("CD1-P10",title),"d4","d8"),
                        TRUE ~ "other"),
  rep = as.integer(sub("^.*, rep([0-9]+)$","\\1",title)))
selected <- labeled %>% filter(assay != "other") %>% arrange(assay,condition,rep)
stopifnot(!anyNA(selected$condition))
background <- runs %>% filter(!grepl("FANS|syncTRAP",title)) %>%
  mutate(assay = "TRAP_background",rep = as.integer(sub("^.*, rep([0-9]+)$","\\1",title)),
         condition = paste0(ifelse(grepl("CD1-P10",title),"d4","d8"),
                           ifelse(grepl(", IP,",title,fixed = TRUE),"_nogfp_IP","_input")),
         electroporated_input = grepl("IVE",title,fixed = TRUE))
print(count(selected,assay,condition))
print(count(background,condition,electroporated_input))
stopifnot(nrow(background) == 14L,!length(intersect(selected$run_accession,background$run_accession)))

# 16a.2  Check run and BioSample identities against the deposited XML
# The original objects and the normalized SRA archive have distinct names,
# sizes and hashes. Sequence pairs are counted as spots.
read_archive <- function(path) {
  document <- read_xml(path)
  packages <- xml_find_all(document,".//EXPERIMENT_PACKAGE")
  bind_rows(lapply(packages,function(package) {
    sample <- xml_text(xml_find_first(package,"./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']"))
    bind_rows(lapply(xml_find_all(package,"./RUN_SET/RUN"),function(run) {
      original <- xml_find_all(run,".//SRAFile[@supertype='Original']")
      original <- original[order(xml_attr(original,"filename"),method = "radix")]
      normalized <- xml_find_all(run,".//SRAFile[@semantic_name='SRA Normalized']")
      stopifnot(length(normalized) == 1L)
      row <- data.frame(run_accession = xml_attr(run,"accession"),sample_check = sample,
                        spots = as.numeric(xml_attr(run,"total_spots")),bases = as.numeric(xml_attr(run,"total_bases")),
                        n_originals = length(original))
      for (j in seq_along(original)) for (field in c("filename","md5","size","url")) {
        row[[paste0(field,j)]] <- xml_attr(original[j],field,default = "")
      }
      for (field in c("filename","md5","size","url")) {
        row[[paste0("archive_",field)]] <- xml_attr(normalized,field,default = "")
      }
      row
    }))
  }))
}
parts <- file.path(sources,paste0("sra_part",0:2,".xml"))
deposits <- bind_rows(lapply(parts,read_archive))
controls <- read_archive(file.path(sources,"sra_background.xml"))
match_runs <- function(rows,metadata) {
  joined <- left_join(rows,metadata,by = "run_accession",relationship = "one-to-one")
  incorrect <- filter(joined,is.na(sample_check) | sample_accession != sample_check |
                             read_count != spots | base_count != bases | library_layout != "PAIRED")
  if (nrow(incorrect)) {print(incorrect[1,c("run_accession","sample_check","spots","read_count")]);stop("Check deposited run")}
  joined
}
main <- match_runs(selected,deposits)
auxiliary <- match_runs(background,controls)
write_tsv(main,"sample_manifest")
write_tsv(auxiliary,"sample_manifest_background")

# 16a.3  Keep the complete candidate manifest separate from the aligned subset
# Original external FASTQs and intermediate BAMs were released. A retained
# alignment cannot establish the upstream conversion or mapping independently.
available <- bind_rows(main,auxiliary) %>% select(run_accession,sample,title,assay,condition,rep)
folders <- file.path(sources,"star",available$run_accession)
available$complete <- file.exists(file.path(folders,"complete.json"))
available$gene_counts <- file.exists(file.path(folders,"ReadsPerGene.out.tab"))
available$junctions <- file.exists(file.path(folders,"SJ.out.tab"))
stopifnot(all(!available$complete | (available$gene_counts & available$junctions)))
print(count(available,assay,condition,complete))
write_tsv(available,"retained_alignments")
