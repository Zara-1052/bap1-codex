# 14_perturbations/section_14e_normal_modules.R
# Does Bap1 RNA align with the normal day-4 to day-8 sync-TRAP transition?
# Unit    Selected Zhao transcript, collapsed to a gene for association
# Inputs  Supplementary Tables 2 and 5, 10a M10 transcript map, 14c gene effects
# Outputs 14_perturbations/tables/zhao_published_normal_* and zhao_guide_table.tsv
# From research/R in cleave run   Rscript 14_perturbations/section_14e_normal_modules.R

suppressPackageStartupMessages({library(readxl);library(dplyr)})
source("14_perturbations/gene_comparisons.R")
out <- "14_perturbations/tables"
file <- "/data2/codex/work/downloads/nuclear/41556_2026_2043_MOESM3_ESM.xlsx"
transcripts <- read.delim("10_rna/tables/gencode_vM10_transcript_gene.tsv") %>%
  transmute(tx = sub("\\..*$","",transcript_id),gid = sub("\\..*$","",gene_id),gene_symbol)
effects <- read.delim(file.path(out,"bap1_effects.tsv.gz"),quote = "",na.strings = c("","NA"))
stopifnot(!anyDuplicated(transcripts$tx))
write_tsv <- function(x,file) {
  readr::write_tsv(x,file.path(out,file),num_threads = 1,na = "")
  cat(file,nrow(x),"rows\n")
}

# 14e.1  Read both selected modules from the figure source
# These rows describe normal developmental change in ribosome-associated RNA,
# not the Brd4 knockdown. Preserve the original M10 transcript-parent join.
sheet <- read_xlsx(file,sheet = "Supplementary Table 2",col_names = FALSE,col_types = "text",
                   .name_repair = "unique_quiet")
fields <- c("tx","name",paste0("input_d4_",1:4),paste0("IP_d4_",1:3),paste0("GFP_d4_",1:6),
            paste0("input_d8_",1:4),paste0("IP_d8_",1:3),paste0("GFP_d8_",1:7))
module_rows <- function(first,label,direction) {
  x <- as.data.frame(sheet[-(1:3),first + seq_along(fields) - 1L])
  names(x) <- fields
  x <- filter(x,!is.na(tx))
  stopifnot(all(startsWith(x$tx,"ENSMUST")))
  x[fields[-(1:2)]] <- lapply(x[fields[-(1:2)]],as.numeric)
  x$panel <- label
  x$direction <- direction
  x$d4_mean_GFP <- rowMeans(x[grep("^GFP_d4",names(x))],na.rm = TRUE)
  x$d8_mean_GFP <- rowMeans(x[grep("^GFP_d8",names(x))],na.rm = TRUE)
  x$normal_d8_minus_d4 <- x$d8_mean_GFP - x$d4_mean_GFP
  for (stage in c("d4","d8")) {
    gfp <- x[[paste0(stage,"_mean_GFP")]]
    x[[paste0(stage,"_gfp_minus_input")]] <- gfp - rowMeans(x[grep(paste0("^input_",stage),names(x))],na.rm = TRUE)
    x[[paste0(stage,"_gfp_minus_noIVE_IP")]] <- gfp - rowMeans(x[grep(paste0("^IP_",stage),names(x))],na.rm = TRUE)
  }
  x
}
early <- module_rows(1L,"d4_enriched","loss")
later <- module_rows(31L,"d8_enriched","gain")
normal <- bind_rows(early,later) %>% left_join(transcripts,by = "tx",relationship = "one-to-one")
stopifnot(!anyDuplicated(normal$tx))
unmatched <- filter(normal,is.na(gid))
print(normal %>% group_by(panel) %>% summarise(rows = n(),unmapped = sum(is.na(gid)),
           minimum = min(normal_d8_minus_d4),maximum = max(normal_d8_minus_d4)))
write_tsv(normal,"zhao_published_normal_transcripts.tsv.gz")

# 14e.2  Retain separate enrichment controls for each module
# A transcript selected in the early group uses its day-4 control contrasts.
# For the late group use the corresponding day-8 contrasts instead.
genes <- normal %>% filter(!is.na(gid)) %>% group_by(panel,gid) %>%
  summarise(direction = first(direction),n_transcripts = n(),
    published_effect = median(normal_d8_minus_d4,na.rm = TRUE),
    gfp_minus_input = median(if (direction == "loss") d4_gfp_minus_input else d8_gfp_minus_input,na.rm = TRUE),
    gfp_minus_noIVE_IP = median(if (direction == "loss") d4_gfp_minus_noIVE_IP else d8_gfp_minus_noIVE_IP,na.rm = TRUE),
    .groups = "drop")
print(count(genes,panel))
write_tsv(genes,"zhao_published_normal_genes.tsv")
# Keep the original control identities as source metadata.
guide_metadata <- read_xlsx(file,sheet = "Supplementary Table 5",skip = 2,trim_ws = FALSE)
write_tsv(guide_metadata,"zhao_guide_table.tsv")

# 14e.3  A negative correlation indicates relative attenuation of maturation
# Exclude genes in both modules from that correlation. Keep each module's
# own membership in its directional test against the unlisted background.
models <- correlations <- list()
for (age in c("adult","p12")) for (cutoff in c(10,50)) {
  population <- filter(effects,stage == age,chrom %in% paste0("chr",1:19),is.finite(bap1),baseline >= cutoff)
  for (label in unique(genes$panel)) {
    module <- filter(genes,panel == label)
    joined <- left_join(population,module,by = "gid",relationship = "one-to-one")
    direction <- unique(module$direction)
    for (long in c(FALSE,TRUE)) {
      fit <- compare_direction(joined,direction,long)
      if (is.null(fit)) next
      models[[length(models)+1L]] <- data.frame(stage = age,panel = label,direction,threshold = cutoff,
                                                long_genes = long,direction_summary(fit))
    }
  }
  both <- inner_join(population,genes,by = "gid",relationship = "one-to-many")
  duplicated_genes <- duplicated(both$gid) | duplicated(both$gid,fromLast = TRUE)
  cat(age,cutoff,"dual module genes",toString(unique(both$gid[duplicated_genes])),"\n")
  correlations[[length(correlations)+1L]] <- data.frame(
    stage = age,panel = "zhao_selected_normal",threshold = cutoff,effect_correlations(both[!duplicated_genes, ]))
}
write_tsv(bind_rows(models),"zhao_published_normal_bap1_metrics.tsv")
write_tsv(bind_rows(correlations),"zhao_published_normal_bap1_correlations.tsv")
