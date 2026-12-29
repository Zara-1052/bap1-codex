# 15_cell_identity/section_15k_rare_sites.R
# Do independently chosen rare-cell accessibility sites change in bulk chromatin?
# Unit    501 bp atlas peak defining a 1,001 bp signal window, then one library
# Inputs  42a–d lineage counts, anchors and measured near windows, 02 track labels
# Outputs 15_cell_identity/tables/site_membership, site_normal, site_libraries, site_effects
# From research/R in mariner_env run   Rscript 15_cell_identity/section_15k_rare_sites.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/locus_contrasts.R")
lineage <- "42_lineage/tables"
out <- "15_cell_identity/tables"
classes <- c("UBC_mature","Microglia","OPC","Interneuron_late","Oligodendrocyte","astro_Bergmann","GC_mature_P63")
tss <- 118478211
write_tsv <- function(x,file) {
  readr::write_tsv(x,file.path(out,file),na = "",num_threads = 1)
  cat(file,nrow(x),"rows\n")
}

# 15k.1  Align the stored peak-count order to the chromatin table
# A matrix column is a library-by-cell-class group. The source row index
# in anchors is zero-based. The matrix includes non-autosomal peak rows.
samples <- read.delim(file.path(lineage,"samples.tsv"),quote = "")
anchors <- readRDS(file.path(lineage,"anchors.rds"))
near <- readRDS(file.path(lineage,"near.rds"))
counts <- readRDS(file.path(lineage,"counts.rds"))
n_peaks <- nrow(counts)
stopifnot(identical(colnames(counts),samples$key_id))
stopifnot(all(colSums(counts) == samples$access_counts),!anyDuplicated(anchors$peak),
          all(near$index_anchor == seq_len(nrow(anchors))-1L),
          all(anchors$order >= 0 & anchors$order < n_peaks))
signal <- as.matrix(near[locus_tracks$track])
peak_counts <- function(use) rowSums(counts[,use,drop = FALSE])[anchors$order + 1L]
p63 <- samples$Dev_stage == "P63"
base <- anchors$primary
granule <- grepl("^(GCP|GC)_",samples$Cell_type)

# 15k.2  Rank peaks by share of observed RNA-independent accessibility
# Require at least five counts in the chosen cell type. For a combined
# reference require at least one count in each P63 animal. A sex-specific
# selection provides a check in the other P63 library.
panels <- list(UBC_diff = which(base & anchors$ref_type == "UBC_diff"))
for (cell in classes) {
  target <- samples$Cell_type == cell
  for (origin in c("both","F","M")) {
    selected <- p63 & (origin == "both" | samples$Sex == origin)
    numerator <- peak_counts(selected & target)
    denominator <- peak_counts(selected)
    keep <- base & numerator >= 5L
    if (origin == "both") {
      keep <- keep & peak_counts(selected & target & samples$Sex == "F") >= 1L &
                     peak_counts(selected & target & samples$Sex == "M") >= 1L
    }
    share <- numerator / (denominator + 1)
    index <- which(keep)
    # The reference reverses a stable ascending sort, so a tie is broken
    # in favor of the last candidate in source order.
    ranked <- index[rev(order(share[index],method = "radix"))]
    sizes <- if (origin == "both" && cell == "UBC_mature") c(100,250,500) else 250
    for (size in sizes) if (length(ranked) >= size) {
      panels[[paste(cell,origin,size,sep = "_")]] <- head(ranked,size)
    }
    cat(cell,origin,length(ranked),"candidates\n")
  }
}
panels$Eomes_promoter <- which(anchors$chrom == "chr9" & anchors$center >= tss-1000 & anchors$center < tss+1000)
panels$Eomes_targets <- which(anchors$target == "Eomes")
panels$Eomes_body <- which(anchors$chrom == "chr9" & anchors$center >= tss & anchors$center < 118486132)
stopifnot(all(lengths(panels) > 0L))
print(lengths(panels))

# 15k.3  Check reference specificity in the available animals at four ages
# Divide observed peak counts by all accessible fragments in that group
# for CPM per site. The share uses all nuclei at just the selected peaks.
membership <- normal <- list()
for (label in names(panels)) {
  chosen <- anchors[panels[[label]], ]
  membership[[label]] <- mutate(select(chosen,peak,chrom,center,order,ref_type,target),panel = label)
  source_type <- sub("_[^_]+_[^_]+$", "",label)
  if (length(strsplit(label,"_",fixed = TRUE)[[1]]) == 2L) source_type <- sub("_.*","",label)
  for (age in c("P63","P14","P07","P04")) {
    at_age <- which(samples$Dev_stage == age)
    for (lib in sort(unique(samples$Lib[at_age]),method = "radix")) {
      j <- at_age[samples$Lib[at_age] == lib]
      m <- samples[j, ]
      stopifnot(n_distinct(m$Sex) == 1L)
      observed <- colSums(counts[chosen$order + 1L,j,drop = FALSE])
      choices <- list(UBC = startsWith(m$Cell_type,"UBC_"),Granule = granule[j],
                      Source = m$Cell_type == source_type,All = m$n > 0)
      for (category in names(choices)) {
        use <- choices[[category]]
        n <- sum(m$n[use])
        if (n == 0) next
        hits <- sum(observed[use])
        total <- sum(m$access_counts[use])
        normal[[length(normal)+1L]] <- data.frame(panel = label,stage = age,lib,sex = m$Sex[1],cell = category,
          n_nuclei = n,n_sites = nrow(chosen),count = hits,at_sites = sum(observed),all_counts = total,
          cpm_per_site = hits / total * 1e6 / nrow(chosen),
          share = if (sum(observed)) hits / sum(observed) else NA_real_)
      }
    }
  }
}
write_tsv(bind_rows(membership),"site_membership.tsv.gz")
write_tsv(bind_rows(normal),"site_normal.tsv.gz")

# 15k.4  Contrast laboratory chromatin after normalizing within each library
# The rare-cell comparator gives the five reference panels equal weight.
# A peak is a measurement site. Inference uses the biological libraries.
distal <- colMeans(signal[base, ,drop = FALSE])
comparators <- paste0(c("Microglia","OPC","Interneuron_late","Oligodendrocyte","astro_Bergmann"),"_both_250")
rare <- rowMeans(vapply(comparators,function(label) {
  colMeans(signal[panels[[label]], ,drop = FALSE])
},numeric(ncol(signal))))
effects <- libraries <- list()
for (label in names(panels)) {
  numerator <- colMeans(signal[panels[[label]], ,drop = FALSE])
  denominators <- list(all_distal = distal)
  if (startsWith(label,"UBC_")) denominators$rare_five <- rare
  for (scale in names(denominators)) {
    if (min(numerator) <= 0) {
      cat(label,"has zero signal in at least one library\n")
      next
    }
    values <- log2(numerator / denominators[[scale]])
    header <- data.frame(panel = label,n_loci = length(panels[[label]]),scale)
    effects[[length(effects)+1L]] <- data.frame(header,chromatin_effect(values),row.names = NULL)
    libraries[[length(libraries)+1L]] <- data.frame(
      locus_tracks[c("track","stage","condition","batch","mark")],header,signal = numerator,
      value = values,row.names = NULL)
  }
}
write_tsv(bind_rows(effects),"site_effects.tsv")
write_tsv(bind_rows(libraries),"site_libraries.tsv.gz")
print(filter(bind_rows(effects),panel == "UBC_mature_both_250") %>%
        select(panel,scale,stage,mark,delta,lo,hi,p_perm))
