# 16_external_rna/section_16s2_eomes.R
# Does external RNA support an Eomes response like that of Bap1 animals?
# Unit    One run or fitted contrast for the single M10 Eomes locus
# Inputs  10a,d,e genes and normalized library counts, 16c/d and 16j/k
# Outputs 16_external_rna/stages/TRAP_KD/eomes_core_*.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16s2_eomes.R

suppressPackageStartupMessages(library(dplyr))
source("14_perturbations/library_scores.R")
out <- "16_external_rna/stages/TRAP_KD"
tables <- "16_external_rna/tables"
rna <- "10_rna/tables"
models <- "16_external_rna/models"
primary <- c("etv1","top1_2b","brd4","slc8a1_all12")
write_eomes <- function(data,name) {
  file <- file.path(out,paste0("eomes_core_",name,".tsv"))
  readr::write_tsv(data,file,na = "")
  cat(file,nrow(data),"rows\n")
}

# 16s2.1  Keep raw strand counts and missing measurements explicit
# Eomes is shorter than 30 kb. It cannot enter the 17a intronic mask.
gene <- filter(read.delim(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv")),gene_symbol == "Eomes")
stopifnot(nrow(gene) == 1L)
print(gene)
write_eomes(gene,"gene")
manifest <- read.delim(file.path(tables,"sample_manifest.tsv"),quote = "") %>%
  filter(assay %in% c("FANS","TRAP_KD")) %>% select(run_accession,assay,condition,rep)
membership <- read.delim(file.path(out,"public_contrast_membership.tsv")) %>% filter(contrast %in% primary)
labels <- membership %>% group_by(run_accession) %>%
  summarise(primary_membership = paste(paste(contrast,condition,sep = "_"),collapse = ";"),.groups = "drop")
qc <- read.delim(file.path(tables,"public_alignment_qc.tsv"),check.names = FALSE)
write_eomes(membership,"membership")
files <- c(core_primary_exon = "star_counts_primary.tsv.gz",STAR_unstranded = "star_counts_unstranded.tsv.gz",
           STAR_R1sense = "star_counts_R1sense.tsv.gz",STAR_R2sense = "star_counts_R2sense.tsv.gz",
           FANS_whole_body = "body_counts_body.tsv.gz",filtered_intronic = "body_counts_introns.tsv.gz")
counts <- availability <- list()
for (measure in names(files)) {
  d <- data.table::fread(file.path(tables,files[[measure]]),data.table = FALSE,nThread = 1)
  found <- which(d$gene_id == gene$gene_id)
  stopifnot(length(found) <= 1L)
  availability[[measure]] <- data.frame(measure,source = files[[measure]],n_samples = ncol(d)-1L,
                                         Eomes_present = length(found) == 1L)
  if (!length(found)) next
  values <- data.frame(measure,gene_id = gene$gene_id,run_accession = names(d)[-1],
                       count = as.numeric(d[found,-1]),assigned_total = colSums(d[-1]),source = files[[measure]])
  counts[[measure]] <- values %>% mutate(CPM = count*1e6/assigned_total) %>%
    left_join(manifest,by = "run_accession",relationship = "one-to-one") %>%
    left_join(labels,by = "run_accession",relationship = "one-to-one") %>%
    left_join(transmute(qc,run_accession,STAR_unique_mapping = .data[["Uniquely mapped reads %"]],
                        strand_ratio_R2_R1 = strand_ratio_R2_to_R1),by = "run_accession",relationship = "one-to-one")
}
stopifnot(nrow(counts$core_primary_exon) == 44L)
write_eomes(bind_rows(counts),"library_counts")
write_eomes(bind_rows(availability),"availability")

# 16s2.2  Which tested comparisons contain this gene?
# Read the re-fits only. Preserve the historical source name as a key.
contrasts <- c(primary,"etv1_all12","top1_2b_all12","top1_2b_alt_fingerprint",
               "top1_2b_metadata_last6","fans_top_ctrl_minus_etv1_ctrl")
subdir <- c(exon = "public_de",body = "public_de_body",introns = "public_de_introns")
estimates <- status <- list()
for (instrument in names(subdir)) for (panel in contrasts) {
  if (instrument != "exon" && panel == "brd4") next
  file <- paste0(panel,"_effects.tsv.gz")
  measured <- data.table::fread(file.path(models,instrument,file),data.table = FALSE,nThread = 1)
  target <- filter(measured,gene_id == gene$gene_id)
  label <- data.frame(measure = if (instrument == "introns") "filtered_intronic" else instrument,
                      contrast = panel,source = file.path(subdir[[instrument]],file))
  status[[length(status)+1L]] <- data.frame(label,Eomes_tested = nrow(target) == 1L)
  if (nrow(target)) estimates[[length(estimates)+1L]] <- data.frame(target,label)
}
effects <- bind_rows(estimates)
print(filter(effects,contrast %in% primary) %>% select(measure,contrast,logFC,FDR,QL_FDR))
write_eomes(effects,"per_perturbation_effects")
write_eomes(bind_rows(status),"fit_availability")

# 16s2.3  Include the two ages and the alternate measurement of adult RNA
lab_files <- c(adult = "adult_te_age_sex_adjusted_genes.tsv",adult_salmon = "salmon_adult_adjusted_genes.tsv",
               p12 = "salmon_p12_adjusted_genes.tsv")
lab_counts <- lab_effects <- list()
for (age in names(lab_files)) {
  model <- read.delim(file.path(rna,lab_files[[age]])) %>% filter(gene_id_unversioned == gene$gene_id_unversioned)
  stopifnot(nrow(model) == 1L)
  lab_effects[[age]] <- mutate(model,stage = age,source = lab_files[[age]])
  lab <- rna_libraries(age)
  values <- lab$counts[gene$gene_id_unversioned, ]
  lab_counts[[age]] <- mutate(lab$metadata,normalized_count = unname(values[sample]),measurement_stage = age)
}
write_eomes(bind_rows(lab_effects),"bap1_effects")
write_eomes(bind_rows(lab_counts),"bap1_library_counts")
