# 15_cell_identity/section_15d_adult_atlas.R
# In normal adult cerebellum, which nuclei contribute the observed Eomes RNA?
# Unit    Nucleus, aggregated by cell class, mouse, region and subtype
# Inputs  Author cluster metadata, retained atlas labels and grouped UMI/detection
#         totals, 15a postnatal Sepp group counts. Raw GEO archive optional.
# Outputs 15_cell_identity/tables/*_umi.tsv.gz, *_det.tsv.gz and focus tables
# From research/R in cleave run   Rscript 15_cell_identity/section_15d_adult_atlas.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/atlas_matrix.R")
out <- "15_cell_identity/tables"
inputs <- "15_cell_identity/inputs"
annotations <- "/data2/codex/work/downloads/cell_identity/cluster_metadata.csv"
# Set this to a local copy of GSE165371_cb_adult_mouse.tar.gz to regenerate
# counts from the original sparse matrix. It was absent on this machine.
archive <- Sys.getenv("RNA_KOZAREVA_ARCHIVE","")
focus <- c("Eomes","Hcrtr2","Dnmt1","Bap1","Trpc3","Plcb4","Calb2","Gabra6","Slc2a3","Zic1",
           "Galntl6","Gprin3","Rasgrf1","Grm1","Grm2","Chrm3","Kirrel3","Lmx1a")
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),num_threads = 1,na = "")
  cat(name,nrow(x),"rows\n")
}

# 15d.1  Anchor every column of the adult atlas to the author's metadata
# The GEO and GitHub regional prefixes can differ. Require the same donor
# and barcode in the same order, then a bijection between the library names.
hash <- strsplit(system2("sha256sum",shQuote(annotations),stdout = TRUE)," +")[[1]][1]
stopifnot(hash == "926197067c450a72fa4a07937d4ccdf4094d4b0556ffec35ce4418ea08d9afb2")
cells <- data.table::fread(annotations,data.table = FALSE,nThread = 1)
names(cells)[1] <- "barcode"
labels <- if (nzchar(archive)) atlas_labels(archive) else readRDS(file.path(inputs,"atlas_labels.rds"))
genes <- labels$genes
stopifnot(length(genes) == 24409L,!anyDuplicated(genes),
          length(labels$barcodes) == nrow(cells), !anyDuplicated(labels$barcodes),!anyDuplicated(cells$barcode))
same <- sub("^[^_]+_", "",labels$barcodes) == sub("^[^_]+_", "",cells$barcode)
if (!all(same)) stop("Mismatched library or barcode at nucleus ",which(!same)[1])
key_names <- data.frame(geo = sub("_[^_]+$", "",labels$barcodes),author = sub("_[^_]+$", "",cells$barcode)) %>%
  count(geo,author)
stopifnot(!anyDuplicated(key_names$geo),!anyDuplicated(key_names$author))
print(filter(key_names,geo != author))
write_tsv(key_names,"atlas_library_key.tsv")

# 15d.2  Keep granule and UBC subclusters distinct
# Group order is the bytewise sort of the five author labels. Store the
# zero-based group codes used to interpret the retained count arrays.
cells <- cells %>% mutate(mouse = sub("^.*_([MF][0-9]+)_.*$", "\\1",barcode),
                          sub = ifelse(cluster %in% c("Granule","UBC"),subcluster,cluster))
stopifnot(!anyNA(cells),all(grepl("^[MF][0-9]+$",cells$mouse)))
members <- cells %>% group_by(cluster,sub,mouse,sex,region)
key <- group_indices(members) - 1L
groups <- members %>% summarise(n_nuclei = n(),umi = sum(nUMI),.groups = "drop") %>%
  mutate(group = row_number()-1L,.before = 1)
stopifnot(identical(groups$cluster[key+1L],cells$cluster))
saveRDS(key,file.path(out,"adult_group_index.rds"))
write_tsv(groups,"kozareva_groups.tsv")

# 15d.3  Sum UMIs and detection counts separately
# The retained aggregate is the earliest complete matrix product here.
# Its column totals and every reported per-cell QC value can be checked
# without assuming that each original gene entry is correct.
if (nzchar(archive)) {
  atlas <- atlas_counts(archive, genes,key)
  cat("Computed counts from the full archived Matrix Market file\n")
} else {
  atlas <- readRDS(file.path(inputs,"atlas_aggregate.rds"))
  cat("Using retained UMI and detection matrices. No raw matrix extraction.\n")
}
umi <- atlas$counts[, , "umi"]
detected <- atlas$counts[, , "detection"]
stopifnot(identical(rownames(umi),genes),all(atlas$qc$nUMI == cells$nUMI),
          all(atlas$qc$nGene == cells$nGene),all(colSums(umi) == groups$umi),
          all(detected <= umi),all(t(detected) <= groups$n_nuclei))
if (nzchar(archive)) saveRDS(atlas,file.path(out,"fresh_atlas_aggregate.rds"))
for (field in c("cluster","sub","region","mouse")) {
  group <- groups[[field]]
  category <- sort(unique(group),method = "radix")
  collapse_counts <- function(x) {
    summed <- rowsum(t(x),match(group,category))
    rownames(summed) <- category
    data.frame(gene = genes,t(summed),check.names = FALSE)
  }
  write_tsv(collapse_counts(umi),paste0(field,"_umi.tsv.gz"))
  write_tsv(collapse_counts(detected),paste0(field,"_det.tsv.gz"))
}
detail <- bind_rows(lapply(intersect(focus,genes),function(gene) {
  data.frame(groups,gene,counts = umi[gene, ],detected = detected[gene, ],cpm = 1e6 * umi[gene, ] / groups$umi)
}))
write_tsv(detail,"adult_focus.tsv.gz")
print(filter(detail,gene == "Eomes") %>%
        mutate(cell = ifelse(cluster %in% c("Granule","UBC"),cluster,"other")) %>%
        group_by(cell) %>% summarise(n = sum(n_nuclei),umi = sum(umi),molecules = sum(counts),
                                     detected = sum(detected),.groups = "drop") %>%
        mutate(share = molecules / sum(molecules),cpm = 1e6*molecules/umi))

# 15d.4  Keep the independent Sepp postnatal atlas on its original age scale
# Count UBC subtypes before collapsing them. Column names may differ by age.
sepp <- read.delim(file.path(out,"sepp_umi.tsv.gz"),quote = "",check.names = FALSE,na.strings = "")
metadata <- read.delim(file.path(out,"sepp_groups.tsv"),quote = "",na.strings = "")
selected <- sepp$symbol %in% focus
ages <- lapply(sort(unique(metadata$stage),method = "radix"),function(age) {
  m <- filter(metadata,stage == age)
  labels <- sort(unique(m$group),method = "radix")
  by_class <- rowsum(t(as.matrix(sepp[selected,m$sample])),match(m$group,labels))
  rownames(by_class) <- labels
  sums <- t(by_class)
  data.frame(symbol = sepp$symbol[selected],sums,total = rowSums(sums),
             UBC = rowSums(sums[,startsWith(labels,"UBC_"),drop = FALSE]),stage = age,check.names = FALSE)
})
age_counts <- bind_rows(ages)
age_counts[is.na(age_counts)] <- 0
write_tsv(age_counts,"sepp_focus.tsv")
