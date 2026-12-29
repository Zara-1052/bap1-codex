# 19_long_genes/section_19e_common_genes.R
# Which long genes support a contrast on every required assay?
# Unit    An M10 gene measured in biological libraries at each age
# Inputs  19a–d profiles, 01 pools, 02 primary tracks, 10a/d/e RNA, 14b discrepancies,
#         20 fragment metadata and BAM lane assignments
# Outputs 19_long_genes/tables/lab{100,25}_{genes.tsv.gz,assays.tsv,profiles.rds}
# From research/R in mariner_env run   Rscript 19_long_genes/section_19e_common_genes.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/assays.R")
source("shared/formats.R")
inputs <- "19_long_genes/tables"
# A suspected exchange of two early antibody names affects how
# tracks enter a model. It does not change the physical 19b measurements.
# See 19q for both identity sensitivities and their separate outputs.
variant <- Sys.getenv("RNA_19_IDENTITY","historical")
stopifnot(variant %in% c("historical","exchange","exclude"))
catalog_path <- if (variant=="historical") "02_chromatin_signals/tables/chromatin_tracks.tsv" else
  file.path("02_chromatin_signals/identity",paste0(variant,".tsv"))
out <- if (variant=="historical") Sys.getenv("RNA_19_REPLAY",inputs) else
  file.path("19_long_genes/identity",variant)
# A separate sensitivity repeats p99 calibration before tile averaging.
rescale <- identical(Sys.getenv("RNA_19_RESCALE"),"1")
if (rescale && variant!="historical") out <- file.path("19_long_genes/identity/rescaled",variant)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cat("Track assignments",catalog_path,"with output in",out,"\n")
rna <- "10_rna/tables"
marker <- "20_fragments/tables"
genes <- read_long(file.path(inputs,"genes.tsv.gz"))
# Preserve the historical %.10g boundary and decimal parser. Both this
# import and the unrounded alternative start with the new 19a–c estimates.
read_displayed <- function(name) {
  folder <- if (rescale && variant!="historical" && name=="intervals") out else inputs
  x <- readRDS(file.path(folder,paste0(name,"_unrounded.rds")))
  for (key in names(x)[vapply(x,is.double,logical(1))]) x[[key]] <- sprintf("%.10g",x[[key]])
  text <- capture.output(write.table(x,quote = FALSE,row.names = FALSE,sep = "\t"))
  io <- reticulate::import("io",convert = FALSE)
  pd <- reticulate::import("pandas",convert = FALSE)
  reticulate::py_to_r(pd$read_table(io$StringIO(paste(text,collapse = "\n"))))
}
intervals <- read_displayed("intervals")
pc1 <- read_displayed("pc1")
external <- read_displayed("external_signal")
public <- readRDS(file.path(inputs,"public_unmasked_contacts.rds"))
stopifnot(identical(genes$gid,intervals$gid),identical(genes$gid,pc1$gid),identical(genes$gid,external$gid))

# Decimal midpoint cases in the ten-digit export depend on low-level
# matrix and logarithm arithmetic. Calculate in R as in assays.R and
# independently check the archived numerical-library path before writing.
np <- reticulate::import("numpy",convert = FALSE)
pd <- reticulate::import("pandas",convert = FALSE)
source("19_long_genes/normal_precision.R")
genes <- import_state_columns(genes)
historical_log <- function(x) {
  computed <- positive_log(x)
  x[!is.finite(computed)] <- NaN
  same_math <- as.numeric(reticulate::py_to_r(np$log2(x)))
  if (is.matrix(x)) {
    dim(same_math) <- dim(x)
    dimnames(same_math) <- dimnames(x)
  }
  stopifnot(max(abs(same_math-computed),na.rm = TRUE) < 1e-12)
  same_math
}
historical_product <- function(a) {
  matrix <- a$x
  matrix[!is.finite(matrix)] <- NaN
  change <- as.numeric(reticulate::py_to_r(np$matmul(np$asfortranarray(matrix),a$beta[1, ])))
  stopifnot(all(is.finite(change) == a$valid),max(abs(change-a$change),na.rm = TRUE) < 1e-12)
  a$change <- change
  a
}

# 19e.1  Normal and genomic predictors are defined before any lab contrast
# Use two untreated maps from the independent perturbation study. A gene
# without valid contacts remains missing on that reference measurement.
for (sample in c("d8_ctrl_m6","d14_ctrl_NovaXP_setA")) {
  d <- public[public$sample == sample, ]
  d <- d[match(genes$gid,d$gid), ]
  stopifnot(identical(d$gid,genes$gid))
  signal <- contact_values(d,historical_log)
  name <- sub("_.*","",sample)
  genes[[paste0(name,"_valid")]] <- d$frac
  for (key in c("enh","gene","enh_supply","enh_uniform","distant","trans_cis")) {
    genes[[paste(name,key,sep = "_")]] <- signal[[key]]
  }
}
for (key in setdiff(names(external),"gid")) genes[[paste0(key,"_signal")]] <- historical_log(external[[key]])
genes <- genes %>% mutate(normal_ac = d14_signal-d4_signal,normal_hic = d14_enh-d8_enh,
    normal_ex = historical_log(.5+adult_GC_defined_mean_gc_cpm),P14_ex = historical_log(.5+P14_GC_defined_mean_gc_cpm),
    P7_ex = historical_log(.5+P7_GC_defined_mean_gc_cpm),log_length = historical_log(as.double(length)),ncg = intervals$ncg,
    density = divide_supported(intervals$nref,intervals$valid_bp)*1000,
    common_fraction = divide_supported(intervals$ncg,intervals$nref),coverage = intervals$frac,
    pc_fraction = pmin(pc1$P13_frac,pc1$adult_frac))

# 19e.2  Chromatin. Use the physical lane for the H2A.Z tracks that have
# matching BAMs. For adult ATAC, use public collection date. All other
# labels are the original catalog batches, including one adult me3 batch.
catalog <- read.delim(catalog_path) %>% filter(role == "primary")
bams <- read.delim(file.path(marker,"local_bams.tsv")) %>% filter(startsWith(sample,"variant_"))
atac <- read.delim(file.path(marker,"public_metadata.tsv")) %>% filter(startsWith(public_name,"ATAC"))
lane <- match(catalog$track,bams$track)
catalog$batch[!is.na(lane)] <- bams$flowcell_lane[lane[!is.na(lane)]]
names_atac <- paste0("ATAC",catalog$condition,catalog$replicate)
use <- catalog$mark == "atac"
catalog$batch[use] <- atac$collection_date[match(names_atac[use],atac$public_name)]
stopifnot(!anyNA(catalog$batch),!anyDuplicated(bams$track),!anyDuplicated(atac$public_name))
write_long(select(catalog,track,stage,mark,batch,condition,replicate),file.path(out,"track_batches.tsv"))
chromatin <- list()
marks <- distinct(catalog,mark,stage) %>% arrange(mark,stage)
for (i in seq_len(nrow(marks))) {
  stage_name <- marks$stage[i]
  modification <- marks$mark[i]
  d <- filter(catalog,stage == stage_name,mark == modification)
  name <- if (modification == "gst" && stage_name == "P13") "gst_P13" else modification
  age <- if (stage_name == "adult") "adult" else "early"
  signal <- historical_log(as.matrix(intervals[d$track]))
  chromatin[[paste(age,name,sep = "_")]] <- assay(name,age,stage_name,"log2",d$track,d$condition == "mut",
                                                category_matrix(d$batch),signal)
}
print(chromatin$adult_ac$design)
print(data.frame(gene = genes$name[1:4],adult_ac = chromatin$adult_ac$change[1:4]))

# 19e.3  DNA. The classified sum is mc + hmc. The share is hmc divided by
# that sum within each library. Neither measurement uses a genomic count sum.
samples <- readRDS("01_measurements/tables/library_qc.rds")
dna <- list()
for (stage_name in c("P12","adult")) {
  d <- samples[samples$stage == stage_name, ]
  age <- if (stage_name == "adult") "adult" else "early"
  design <- category_matrix(paste(d$sex,d$batch,sep = "_"))
  mc <- 100*as.matrix(intervals[paste0(d$sample_id,"_mc")])
  hmc <- 100*as.matrix(intervals[paste0(d$sample_id,"_hmc")])
  values <- list(mc = mc,hmc = hmc,total = mc+hmc,share = 100*divide_supported(hmc,mc+hmc))
  for (key in names(values)) {
    dna[[paste(age,key,sep = "_")]] <- assay(key,age,stage_name,"points",d$sample_id,d$condition == "mutant",
                                             design,values[[key]])
  }
}

# 19e.4  RNA. Distinguish these log-count differences from DESeq2 effects
# in genes$adult_RNA and genes$p12_RNA. A missing RNA fit stays missing.
libraries <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
expression <- list()
for (stage_name in c("adult","p12")) {
  d <- filter(libraries,stage == stage_name)
  age <- if (stage_name == "adult") "adult" else "early"
  design <- category_matrix(d$age_days)
  if (stage_name == "p12") design <- cbind(design,male = d$sex == "male") else {
    stopifnot(ncol(design) == nrow(unique(d[c("age_days","birth_date","collection_date","sex")])))
  }
  counts <- reticulate::py_to_r(pd$read_table(file.path(rna,paste0("salmon_",stage_name,"_adjusted_normalized_counts.tsv"))))
  values <- as.matrix(counts[match(genes$gene_id,counts$gene_id),d$accession])
  expression[[paste0(age,"_exons")]] <- assay("exons",age,stage_name,"log2",d$accession,d$condition == "mut",
                                           design,historical_log(values+.5))
  if (age == "adult") {
    te <- reticulate::py_to_r(pd$read_table(file.path(rna,"adult_te_genes.tsv")))
    genomic <- as.matrix(te[match(genes$gene_id,te$gene_id),paste0("normalized_",d$public_name)])
    expression$adult_TE <- assay("TE",age,stage_name,"log2",d$public_name,d$condition == "mut",
                                  design,historical_log(genomic+.5))
  }
}

# 19e.5  Repeat the laboratory comparison at two independent bin widths
# Twelve maps measure the same genes. For each bin width require at least
# half the gene span represented. Exclude both original and revised parents
# of contact transcripts that changed assignment between annotations.
problems <- read_long("14_perturbations/tables/published_transcript_discrepancies.tsv") %>%
  filter(panel_type == "contact_long_gene",changed_parent)
print(select(problems,tx,original_gid,m11_gid,verified_reason))
essential <- c("early_enh","adult_enh","early_PC1","adult_PC1","early_ac","adult_ac","early_ub",
               "adult_ub","early_mc","adult_mc","early_hmc","adult_hmc","adult_atac")
for (tag in c("lab100","lab25")) {
  data <- genes
  counts <- readRDS(file.path(inputs,paste0(tag,"_contacts.rds")))
  contact <- contact_matrix(counts,data$gid,log_signal = historical_log)
  data$map_fraction <- contact$fraction
  spatial <- list()
  for (stage_name in c("P13","adult")) {
    age <- if (stage_name == "adult") "adult" else "early"
    labels <- paste0(stage_name,"_",replicates)
    mutant <- grepl("mut",labels)
    design <- matrix(1,length(labels),1)
    spatial[[paste0(age,"_PC1")]] <- assay("PC1",age,stage_name,"PC1",labels,mutant,design,pc1[labels])
    for (key in names(contact$signals)) {
      spatial[[paste(age,key,sep = "_")]] <- assay(key,age,stage_name,"log2",labels,mutant,design,
                                                    contact$signals[[key]][,labels])
    }
  }
  assays <- lapply(c(spatial,chromatin,dna,expression),historical_product)
  stopifnot(!anyDuplicated(names(assays)),all(essential %in% names(assays)))
  for (id in names(assays)) {
    a <- assays[[id]]
    data[[paste0(id,"_base")]] <- a$base
    data[[paste0(id,"_diff")]] <- a$change
    data[[paste0(id,"_mean")]] <- a$mean
  }
  data$changed_parent <- data$gid %in% union(problems$original_gid,problems$m11_gid)
  data$expressed <- is.finite(data$adult_mean) & data$adult_mean >= 10 & is.finite(data$adult_RNA)
  data$full_support <- with(data,biotype == "protein_coding" & length >= 100000 & !cre & !changed_parent &
                                    ncg >= 100 & coverage >= .5 & map_fraction >= .5 & pc_fraction >= .5)
  data$measured <- Reduce("&",lapply(assays[essential],"[[","valid"))
  data$main <- data$expressed & data$full_support & data$measured
  report <- bind_rows(lapply(names(assays),function(k) {
    a <- assays[[k]]
    data.frame(k,stage = a$stage,units = a$units,name = a$name,ok_all = sum(a$valid),
      ok_main = sum(a$valid[data$main]),n = sum(data$main),n_control = sum(!a$mutant),n_mutant = sum(a$mutant),
      df = a$df,samples = paste(a$labels,collapse = ","))
  }))
  print(count(filter(data,main),panel))
  write_long(report,file.path(out,paste0(tag,"_assays.tsv")))
  write_long(data,file.path(out,paste0(tag,"_genes.tsv.gz")),digits = 10L)
  saveRDS(assays,file.path(out,paste0(tag,"_profiles.rds")))
}
