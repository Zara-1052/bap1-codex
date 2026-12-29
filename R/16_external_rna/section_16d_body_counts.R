# 16_external_rna/section_16d_body_counts.R
# Do the FANS intronic measurements represent a subset of gene-body RNA?
# Unit    One paired fragment within a library and gene, or one eligible tenth
# Inputs  16b annotation, 16c exon counts, 17a SAF, retained per-library counts
# Outputs 16_external_rna/tables/body_* and reference_intronic_deciles_*.tsv.gz
# From research/R in cleave run   Rscript 16_external_rna/section_16d_body_counts.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_alignments.R")
out <- "16_external_rna/tables"
stage_dir <- "16_external_rna/stages"
source_data <- "../investigations/perturbation_rna/results/body_counts"
qc <- read.delim(file.path(out,"public_alignment_qc.tsv"),check.names = FALSE)
fans <- filter(qc,assay == "FANS")
primary <- data.table::fread(file.path(out,"star_counts_primary.tsv.gz"),data.table = FALSE,nThread = 1)
stopifnot(all(fans$strand_ratio_R2_to_R1 > 3))
write_counts <- function(x,label) {
  path <- file.path(out,paste0(label,".tsv.gz"))
  data.table::fwrite(x,path,sep = "\t",quote = FALSE,nThread = 1)
  cat(path,nrow(x),"rows\n")
}

# 16d.1  Match the exact disjoint bases measured in the Bap1 libraries
# A single tenth can have many surviving pieces. The denominator is retained
# sequence in bp. A tenth with no sequence is missing, never a measured zero.
pieces <- read.delim("17_introns/tables/intron.saf")
decile_order <- unique(pieces$GeneID)
annotation <- pieces %>% group_by(GeneID) %>%
  summarise(length = sum(End-Start+1L),chrom = first(Chr),strand = first(Strand),.groups = "drop") %>%
  mutate(gid = sub("_[0-9]$","",GeneID),decile = as.integer(sub("^.*_","",GeneID)))
stopifnot(!anyNA(annotation$decile),all(annotation$length > 0L))
write_counts(annotation,"reference_intronic_decile_annotation")
body <- read.delim("16_external_rna/body_annotation/gene_body.saf") %>%
  transmute(gene_id = GeneID,Chr,Start,End,Strand,Length = End-Start+1L)
stable_id <- sub("\\..*$","",body$gene_id)
stopifnot(!anyDuplicated(stable_id))
write_counts(body,"body_features_body")

# 16d.2  Re-derive the library totals from retained fragment assignments
# 17b shows how aligned blocks were assigned to a gene and tenth. Only the
# resulting counts survived for these public libraries. Overlap, clipping
# and insertion flags can coincide within a single sense fragment.
variants <- c("sense","opposite","soft_clipped","insertion","overlap","no_clip_or_insertion")
read_body <- function(row) {
  id <- row$run_accession
  folder <- file.path(source_data,id)
  marker <- jsonlite::fromJSON(file.path(folder,"complete.json"),simplifyVector = FALSE)
  stopifnot(marker$accession == id)
  hashes <- verify_files(folder,marker$count_sha256)
  whole <- body_measurements(file.path(folder,"body.tsv"))
  names(whole)[1] <- "gene_id"
  if (!identical(whole[names(body)],body)) stop("Body features differ in ",id)
  tenths <- data.table::fread(file.path(folder,"intron_deciles.tsv"),data.table = FALSE,nThread = 1)
  stopifnot(identical(tenths$GeneID,decile_order),identical(names(tenths)[-1],variants),
            all(as.matrix(tenths[variants]) >= 0),
            all(as.matrix(tenths[variants[-(1:2)]]) <= tenths$sense),
            all(tenths$soft_clipped + tenths$no_clip_or_insertion <= tenths$sense))
  totals <- colSums(tenths[variants])
  unique_pairs <- row[["Uniquely mapped reads number"]]
  stopifnot(sum(whole$pairs) <= unique_pairs,sum(totals[1:2]) <= unique_pairs)
  per_gene <- rowsum(tenths$sense,sub("_[0-9]$","",tenths$GeneID))
  parent <- match(rownames(per_gene),stable_id)
  excess <- which(per_gene[,1] > whole$pairs[parent])
  if (length(excess)) stop(id," more intronic than whole-body pairs in ",rownames(per_gene)[excess[1]])
  stopifnot(!anyNA(parent))
  outcome <- data.frame(run_accession = id,condition = row$condition,rep = row$rep,
    body = sum(whole$pairs),exons = NA_real_,intronic_deciles_sense = totals[1],
    intronic_deciles_opposite = totals[2],n_intronic_body_subset_check = nrow(per_gene),
    exon_log_count_pearson = NA_real_,exon_total_ratio = NA_real_,row.names = NULL)
  # In one control and one Etv1 sample compare the featureCounts exon union
  # with STAR. Both measurements must refer to the very same gene subset.
  if (id %in% c("SRR39685817","SRR39685811")) {
    union <- body_measurements(file.path(folder,"exons.tsv"))
    shared <- intersect(union$Geneid,primary$gene_id)
    left <- primary[[id]][match(shared,primary$gene_id)]
    right <- union$pairs[match(shared,union$Geneid)]
    outcome$exons <- sum(union$pairs)
    outcome$exon_log_count_pearson <- cor(log1p(left),log1p(right))
    outcome$exon_total_ratio <- sum(right)/sum(left)
  }
  outcome[paste0("intronic_decile_",variants)] <- as.list(totals)
  list(whole = whole$pairs,tenths = tenths,subsets = outcome,hashes = hashes)
}
first_run <- read_body(fans[1, ])
print(first_run$subsets)
print(head(first_run$tenths))

# 16d.3  Assemble whole-body and intronic counts without averaging libraries
observations <- c(list(first_run),lapply(2:nrow(fans),function(i) read_body(fans[i, ])))
names(observations) <- fans$run_accession
whole_counts <- data.frame(gene_id = body$gene_id,
                           lapply(observations,"[[","whole"),check.names = FALSE)
write_counts(whole_counts,"body_counts_body")
tenth_counts <- lapply(variants,function(variant) {
  per_run <- vapply(observations,function(x) x$tenths[[variant]],integer(length(decile_order)))
  write_counts(data.frame(GeneID = decile_order,per_run,check.names = FALSE),
               paste0("reference_intronic_deciles_",variant))
  per_run
})
names(tenth_counts) <- variants
intronic <- rowsum(tenth_counts$sense,sub("_[0-9]$","",decile_order))
versioned <- body$gene_id[match(rownames(intronic),stable_id)]
stopifnot(!anyNA(versioned))
write_counts(data.frame(gene_id = versioned,intronic,check.names = FALSE),"body_counts_introns")

# Only FANS libraries contribute to the whole-body and intronic analyses.
summary <- bind_rows(lapply(observations,"[[","subsets"))
readr::write_tsv(summary,file.path(out,"body_count_qc.tsv"),na = "")
readr::write_tsv(bind_rows(lapply(observations,"[[","hashes")),file.path(out,"body_hashes.tsv"))
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  included <- read.delim(file.path(stage_dir,stage,"public_alignment_qc.tsv"))
  stage_qc <- semi_join(summary,included,by = "run_accession")
  readr::write_tsv(stage_qc,file.path(stage_dir,stage,"body_count_qc.tsv"),na = "")
  cat(stage,nrow(stage_qc),"FANS runs\n")
}
