# 15_cell_identity/section_15e_eomes_panels.R
# Is the Eomes decrease shared by independent UBC markers in the same nuclei?
# Unit    Atlas-derived panel scored once per Bap1 animal
# Inputs  15a postnatal groups, 15d adult atlas, 10a,d adjusted RNA, Cre mask
# Outputs 15_cell_identity/tables/{gene_context,membership*,scores}.tsv.gz and effects.tsv
# From research/R in cleave run   Rscript 15_cell_identity/section_15e_eomes_panels.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/atlas_models.R")
rna <- "10_rna/tables"
out <- "15_cell_identity/tables"
inputs <- "15_cell_identity/inputs"
cre_bed <- "/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"
ages <- c("p12","adult")
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),num_threads = 1,na = "")
  cat(name,nrow(x),"rows\n")
}
metadata <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
metadata$stratum <- adult_sample_strata(metadata)

# 15e.1  Require expression in both age groups before seeing the sign
# Use conventional gene symbols only when unambiguous in each RNA table.
# Remove sex chromosomes, noncoding genes and any overlap with a Cre artifact.
information <- logs <- list()
for (age in ages) {
  prefix <- file.path(rna,paste0("salmon_",age,"_adjusted"))
  x <- read.delim(paste0(prefix,"_genes.tsv"))
  unique_symbol <- !is.na(x$gene_symbol) & !duplicated(x$gene_symbol) & !duplicated(x$gene_symbol,fromLast = TRUE)
  x <- x[unique_symbol, ]
  raw <- read.delim(paste0(prefix,"_normalized_counts.tsv"),row.names = 1)
  counts <- as.matrix(raw[match(x$gene_id,rownames(raw)), ])
  rownames(counts) <- x$gene_symbol
  high <- which(x$baseMean >= 10)
  stopifnot(all(is.finite(counts[high, ])),max(abs(rowMeans(counts[high, ])-x$baseMean[high])) < 1e-6)
  logs[[age]] <- log2(1 + counts)
  gene_keys <- x[c("gene_symbol","gene_id","gene_id_unversioned","chrom","start","end","strand","biotype")]
  if (age == "p12") genes <- gene_keys else stopifnot(identical(genes,gene_keys))
  result <- x[c("baseMean","log2FoldChange","lfcSE","padj")]
  names(result) <- paste(age,names(result),sep = "_")
  information[[age]] <- result
}
info <- bind_cols(genes,information$p12,information$adult) %>% rename(gene = gene_symbol)
cre <- read.delim(cre_bed,header = FALSE)
masked <- rep(FALSE,nrow(info))
for (i in seq_len(nrow(cre))) {
  masked <- masked | (info$chrom == cre[i,1] & info$start < cre[i,3] & info$end > cre[i,2])
}
info$eligible <- with(info,chrom %in% paste0("chr",1:19) & biotype == "protein_coding" &
                      !masked & is.finite(p12_baseMean) & p12_baseMean >= 10 &
                      is.finite(adult_baseMean) & adult_baseMean >= 10)
eligible <- info$gene[info$eligible]
cat(length(eligible),"uniquely mapped and expressed autosomal coding genes\n")

# 15e.2  Rank cell classes by their share of each gene's atlas UMIs
# The denominator here is all molecules of one gene across all nuclei.
# This differs from CPM within a cell class. Exclude Eomes before ranking.
umi <- read.delim(file.path(out,"cluster_umi.tsv.gz"),row.names = 1,check.names = FALSE)
det <- read.delim(file.path(out,"cluster_det.tsv.gz"),row.names = 1,check.names = FALSE)
stopifnot(identical(dimnames(umi),dimnames(det)))
share <- as.matrix(umi) / rowSums(umi)
common <- rownames(umi) %in% eligible & rownames(umi) != "Eomes"
rank_panel <- function(values,keep,n) {
  x <- values[which(keep)]
  # Preserve source gene order at a tied boundary.
  x[head(order(-x,method = "radix"),n)]
}
ubc <- rank_panel(share[,"UBC"],common & det$UBC >= 20,20)
print(ubc)
panels <- list()
for (cell in colnames(umi)) {
  keep <- common & det[[cell]] >= 20
  for (number in c(10,20,50,100)) {
    if (sum(keep) < number) next
    panels[[paste(cell,number,sep = "_")]] <- rank_panel(share[,cell],keep,number)
  }
}
# Fraction cutoffs use atlas order, without selecting a fixed number.
for (minimum in c(.5,.25,.1,.05,.025,.01)) {
  keep <- which(common & det$UBC >= 20 & share[,"UBC"] >= minimum)
  if (length(keep)) panels[[paste0("fraction_",minimum)]] <- share[keep,"UBC"]
}
stopifnot(identical(panels$UBC_20,ubc))

# 15e.3  Separate posterior dissection and postnatal subtype alternatives
# Determine specificity using an independent atlas, then apply each selected
# panel to both Bap1 cohorts. IX and X are the posterior comparison regions.
groups <- read.delim(file.path(out,"kozareva_groups.tsv"))
atlas <- if (nzchar(Sys.getenv("RNA_KOZAREVA_ARCHIVE"))) {
  readRDS(file.path(out,"fresh_atlas_aggregate.rds"))
} else readRDS(file.path(inputs,"atlas_aggregate.rds"))
stopifnot(identical(rownames(atlas$counts),rownames(umi)))
regional <- c("Granule","Purkinje","MLI1","Bergmann")
posterior <- groups$region %in% c("IX","X")
for (cell in regional) for (side in c("IX_X","other")) {
  use <- groups$cluster == cell & if (side == "IX_X") posterior else !posterior
  totals <- rowSums(atlas$counts[,use,"umi",drop = FALSE])
  detected <- rowSums(atlas$counts[,use,"detection",drop = FALSE])
  values <- totals / rowSums(umi)
  panels[[paste(cell,side,sep = "_")]] <- rank_panel(values,common & detected >= 20,20L)
}
sepp <- read.delim(file.path(out,"sepp_umi.tsv.gz"),check.names = FALSE)
sepp_groups <- read.delim(file.path(out,"sepp_groups.tsv"),na.strings = "")
reference_names <- info$gene[match(sepp$gid,info$gene_id_unversioned)]
windows <- list(postnatal = c("P0","P4","P7","P14"),later = c("P4","P7","P14"))
for (period in names(windows)) {
  groups_at_age <- filter(sepp_groups,stage %in% windows[[period]])
  counts <- rowsum(t(as.matrix(sepp[groups_at_age$sample])),groups_at_age$group)
  total <- colSums(counts)
  for (cell in c("UBC_Hcrtr2","UBC_Trpc3","UBC_diff","UBC")) {
    x <- if (cell == "UBC") colSums(counts[startsWith(rownames(counts),"UBC_"), ,drop = FALSE]) else counts[cell, ]
    values <- setNames(x / total,reference_names)
    keep <- reference_names %in% eligible & !reference_names %in% c("Eomes","Hcrtr2") & x >= 4
    if (sum(keep) >= 20L) panels[[paste("Sepp",period,cell,sep = "_")]] <- rank_panel(values,keep,20L)
  }
}

# 15e.4  Preserve historical membership and resolve its three label fields
# Depending on the original pandas index, the symbol was written into gene,
# index or gid. Write the historical structure and a corrected, unambiguous
# table. Score membership by the actual symbols in both variants.
reference <- data.frame(gene = rownames(umi),as.data.frame(share,check.names = FALSE),
                        umi_UBC = umi$UBC,umi_Granule = umi$Granule,det_UBC = det$UBC,det_Granule = det$Granule)
names(reference)[1L+seq_len(ncol(share))] <- paste0("frac_",colnames(share))
context <- left_join(info,reference,by = "gene",relationship = "one-to-one")
write_tsv(context,"gene_context.tsv.gz")
members <- bind_rows(lapply(names(panels),function(label) {
  ranks <- panels[[label]]
  rows <- context[match(names(ranks),context$gene), ]
  stopifnot(!anyNA(rows$gene),all(rows$eligible))
  data.frame(rows,panel = label,frac = unname(ranks),rank = seq_along(ranks))
}))
write_tsv(members,"membership_resolved.tsv.gz")
regional_rows <- grepl("_(IX_X|other)$",members$panel)
sepp_rows <- startsWith(members$panel,"Sepp_")
legacy <- members
legacy$index <- ifelse(regional_rows,members$gene,NA_character_)
legacy$gid <- ifelse(sepp_rows,members$gene,NA_character_)
legacy$gene[regional_rows | sepp_rows] <- NA_character_
stopifnot(identical(coalesce(legacy$gene,legacy$index,legacy$gid),members$gene))
write_tsv(legacy,"membership.tsv.gz")
cat(sum(is.na(legacy$gene)),"historical gene labels moved from index or gid\n")

# 15e.5  Compare one score per animal, with and without covariates
# The primary 20-marker test asks whether Eomes shifts more than other UBC
# candidates. Additional comparisons probe granule RNA, region and subtype.
contrasts <- list(Eomes_vs_UBC = c("Eomes","UBC_20"),UBC_vs_GC = c("UBC_20","Granule_20"),
                  Eomes_vs_GC = c("Eomes","Granule_20"))
for (cell in regional) contrasts[[paste0(cell,"_regional")]] <- paste0(cell,c("_IX_X","_other"))
for (period in names(windows)) {
  contrasts[[paste0("Sepp_",period,"_subtype")]] <- paste0("Sepp_",period,c("_UBC_Hcrtr2","_UBC_Trpc3"))
}
scores <- fits <- list()
for (age in ages) {
  x <- logs[[age]]
  m <- metadata[match(colnames(x),metadata$accession), ]
  stopifnot(all(m$stage == age))
  values <- lapply(panels,function(ranks) colMeans(x[names(ranks), ,drop = FALSE]))
  for (gene in c("Eomes","Hcrtr2","Dnmt1")) values[[gene]] <- x[gene, ]
  for (label in names(contrasts)) {
    pair <- contrasts[[label]]
    if (all(pair %in% names(values))) values[[label]] <- values[[pair[1]]] - values[[pair[2]]]
  }
  for (label in names(values)) {
    y <- values[[label]]
    scores[[length(scores)+1L]] <- data.frame(rename(m,index = accession),panel = label,score = y)
    ids <- if (label %in% names(panels)) names(panels[[label]]) else intersect(label,info$gene)
    f <- info[[paste0(age,"_log2FoldChange")]][match(ids,info$gene)]
    q <- info[[paste0(age,"_padj")]][match(ids,info$gene)]
    for (adjust in c(TRUE,FALSE)) {
      fits[[length(fits)+1L]] <- data.frame(panel = label,stage = age,adjust,score_model(y,m,adjust),
        n = length(f), n_down = sum(f < 0,na.rm = TRUE),n_up = sum(f > 0,na.rm = TRUE),
        n_missing = sum(is.na(f)),n_down05 = sum(f < 0 & q < .05,na.rm = TRUE),
        n_up05 = sum(f > 0 & q < .05,na.rm = TRUE),med = median(f,na.rm = TRUE),
        frac_min = if (label %in% names(panels)) min(panels[[label]]) else NA_real_,
        frac_max = if (label %in% names(panels)) max(panels[[label]]) else NA_real_)
    }
  }
}
effects <- bind_rows(fits) %>% group_by(adjust,stage) %>% mutate(q = p.adjust(p,"BH")) %>% ungroup()
print(filter(effects,adjust,panel %in% c("Eomes","UBC_20","Eomes_vs_UBC","Eomes_vs_GC")) %>%
        select(panel,stage,delta,lo,hi,q))
write_tsv(effects,"effects.tsv")
write_tsv(bind_rows(scores),"scores.tsv.gz")
