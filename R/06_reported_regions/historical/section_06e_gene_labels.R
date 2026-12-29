# 06_reported_regions/historical/section_06e_gene_labels.R
# How did the two shared lab configurations define gene and chromatin classes?
# Unit: one selected DMR per symbol and mark, plus original regional rows.
# Inputs: dated P12/adult vM25 DMR files, supplied TSS regions, six historical
# peak sets per age and knownGene mm10. Outputs: historical/annotations/.
# Working directory: research/R
# Rscript 06_reported_regions/historical/section_06e_gene_labels.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(dplyr)
})
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
mariner <- file.path(repos, "mariner_hi-c")
early <- file.path(repos, "early-modality")
releases <- c(P12 = file.path(early, "Results"),
              adult = file.path(mariner, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"))
out <- "06_reported_regions/historical/annotations"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
feature <- c("genes","cpg_islands","cpg_shores","cpg_shelves","promoters","tss_region")
timestamps <- list(P12 = paste0("20261008_",c("101358","100703","101136","100903","101604","101802")),
                   adult = paste0("20260402_",c("191818","191006","191531","191227","192045","192302")))
cutoff <- .05
radius <- 2000L
tss_file <- file.path(mariner, "biomodal/downstream/modality/mm10/gencode.vM25.mouse.tss_region.annotation.bed.gz")
libraries <- readRDS("01_measurements/tables/library_qc.rds")
data.table::setDTthreads(2L)

# 1. The original DMR format sometimes has no gene column. Preserve the
# fallback to the annotation label and the original plotting cap at 300.
load_calls <- function(stage, kind, mark) {
  ts <- timestamps[[stage]][match(kind, feature)]
  file <- file.path(releases[[stage]], paste0("gencode.vM25.mouse.",kind,".annotation"),
      paste0("DMR_",ts), paste0("DMR_",mark,"_control__mutant_",ts,".bed"))
  x <- read.delim(file, check.names = FALSE, quote = "", comment.char = "")
  if (ncol(x) == 13L) x$Name <- x$Annotation
  stopifnot(ncol(x) == 14L)
  x %>% transmute(chr = paste0("chr", Chromosome), start = Start, end = End, num_contexts, mean_coverage,
      mean_mod_group1 = mean_mod_group_1, mean_mod_group2 = mean_mod_group_2,
      mod_fold_change, mod_difference, test_statistic, dmr_pvalue, dmr_qvalue, annotation = Annotation,
      gene = Name, significant = dmr_qvalue < cutoff,
      direction = if_else(mod_difference > 0,"Hypermethylated","Hypomethylated"),
      neg_log10_q = -log10(pmax(dmr_qvalue, 1e-300, na.rm = TRUE)))
}
gene_minimum <- function(x) x %>% group_by(gene) %>% slice_min(dmr_qvalue, n = 1, with_ties = FALSE) %>% ungroup()
unique_coordinates <- function(x) {
  unique_rows <- x %>% distinct(chr,start,end,num_contexts,mean_coverage,mean_mod_group1,
                               mean_mod_group2,mod_difference,dmr_pvalue,dmr_qvalue)
  if (anyDuplicated(unique_rows[c("chr","start","end")])) stop("Conflicting regional statistics")
  distinct(x, chr, start, end, .keep_all = TRUE)
}
regional <- gene_sets <- list()
for (age in names(releases)) {
  bioqc <- Sys.glob(file.path(releases[[age]], "BioQC*/bio*.json"))
  stopifnot(length(bioqc) == 1L)
  cov <- jsonlite::read_json(bioqc, simplifyVector = TRUE)$sample_coverages
  stopifnot(setequal(cov$sample_id, libraries$sample_id[libraries$stage == age]))
  for (kind in feature) for (mark in c("mc","hmc")) {
    x <- load_calls(age, kind, mark)
    if (kind == "genes") {
      used <- gene_minimum(x)
      gene_sets[[paste(age,mark,sep = "_")]] <- used
    } else {
      used <- if (age == "P12") unique_coordinates(x) else x
    }
    regional[[paste(age,kind,mark)]] <- data.frame(age, kind, mark, raw = nrow(x), retained = nrow(used),
       called = sum(used$significant), percent = 100 * mean(used$significant),
       higher = sum(used$significant & used$mod_difference > 0),
       lower = sum(used$significant & used$mod_difference < 0))
  }
}
region_counts <- bind_rows(regional)
print(region_counts)
write_precise(region_counts, file.path(out, "regional_counts.tsv"))
saveRDS(gene_sets, file.path(out,"gene_calls.rds"))

# 2. Early signs are *learned* from marginal directions of significant
# calls. Adult coordinated signs were explicitly defined as more mC and
# less hmC. These historical pairings operate on a symbol. See 06b for
# the alternative matching of intervals.
for (age in names(releases)) {
  m <- filter(gene_sets[[paste0(age,"_mc")]], significant)
  h <- filter(gene_sets[[paste0(age,"_hmc")]], significant)
  dominant <- function(z) if (sum(z > 0) > sum(z <= 0)) 1 else -1
  m_sign <- if (age == "P12") dominant(m$mod_difference) else 1
  h_sign <- if (age == "P12") dominant(h$mod_difference) else -1
  paired <- inner_join(transmute(m, gene, mc_diff = mod_difference, mc_q = dmr_qvalue,
              mc_ctrl = mean_mod_group1, mc_mut = mean_mod_group2),
       transmute(h, gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                 hmc_ctrl = mean_mod_group1, hmc_mut = mean_mod_group2),
       by = "gene", relationship = "one-to-one") %>%
       mutate(coordinated_pattern = sign(mc_diff) == m_sign & sign(hmc_diff) == h_sign,
              combined_effect = abs(mc_diff) + abs(hmc_diff)) %>% arrange(desc(combined_effect))
  write_precise(paired, file.path(out, paste0(age, "_coordinated.tsv")))
  gene_groups <- list(mc_hypo = m$gene[m$mod_difference < 0], mc_hyper = m$gene[m$mod_difference > 0],
     hmc_hyper = h$gene[h$mod_difference > 0], hmc_hypo = h$gene[h$mod_difference < 0],
     coord_dominant = paired$gene[paired$coordinated_pattern],
     coord_opposite = paired$gene[sign(paired$mc_diff) == -m_sign & sign(paired$hmc_diff) == -h_sign])
  group_table <- bind_rows(lapply(gene_groups, function(g) data.frame(gene = g)), .id = "group")
  print(count(group_table, group))
  write_precise(group_table, file.path(out, paste0(age, "_groups.tsv")))
  if (age == "P12") {
    ranking <- paired %>% filter(coordinated_pattern) %>%
      mutate(combined_neg_log10_q = -log10(mc_q) - log10(hmc_q)) %>%
      arrange(desc(combined_neg_log10_q))
    stopifnot(all(is.finite(ranking$combined_neg_log10_q)))
    print(head(ranking$gene, 10))
    write_precise(head(ranking, 10), file.path(out,"P12_key_genes.tsv"))
  }
}

# 3. Rebuild the six overlap flags in the recorded order. The first
# branch uses the supplied integer positions as inclusive endpoints.
# The second explicitly treats peak files as BED, and restores the gene
# interval and TSS base to their GTF positions.
load_marks <- function(age, bed) {
  tag <- if (age == "adult") "Late" else "Early"
  names <- c("H3K27ac","H3K27me3","H3K4me1","H3K4me3")
  files <- c(file.path(mariner,"peaks/CTCF.bed"),
     file.path(mariner,"peaks/beds",paste0(names,"Cerebellum",tag,c(2,1,1,2),".bed")),
     file.path(mariner,"peaks/beds",paste0("Bivalent_Cerebellum_",tag,".bed")))
  setNames(lapply(files,function(file) {
    x <- data.table::fread(file, select = 1:3, header = FALSE)
    GRanges(x$V1, IRanges(x$V2 + as.integer(bed), x$V3))
  }), paste0(c("CTCF", names, "Bivalent"), "_overlap"))
}
flags <- function(peaks, chr, start, end, eligible = rep(TRUE, length(chr))) {
  ranges <- GRanges(chr[eligible], IRanges(start[eligible], end[eligible]))
  as.data.frame(lapply(peaks, function(s) {
    hit <- logical(length(chr))
    hit[eligible] <- countOverlaps(ranges, s) > 0
    hit
  }))
}
tss <- data.table::fread(tss_file, data.table = FALSE) %>%
  transmute(gene = Name, chr = paste0("chr",Chromosome), tss = (Start + End)/2) %>%
  distinct()
assembly <- GenomicFeatures::genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
known_starts <- resize(assembly, width = 1L, fix = "start")

# 4. Early and adult state rules have the same priority but different
# geometry. At P12 use each gene's own TSS and then the rest of its body.
# Adults use whole-gene overlaps and distance to the nearest known start.
assign_state <- function(x, age, chip, corrected) {
  delta <- as.integer(corrected)
  full <- flags(chip, x$chr, x$start + delta, x$end + delta)
  result <- bind_cols(x, full)
  if (age == "P12") {
    matched <- x %>% mutate(row = row_number()) %>%
      inner_join(tss, by = c("gene","chr"), relationship = "many-to-many") %>%
      filter(tss == start | tss == end) %>% arrange(row)
    stopifnot(identical(matched$row, seq_len(nrow(x))))
    forward <- matched$tss == matched$start
    center <- matched$tss + delta
    left <- ifelse(forward, center + radius + 1L, matched$start + delta)
    right <- ifelse(forward, matched$end + delta, center - radius - 1L)
    has_body <- right > left
    promoter <- flags(chip, x$chr, center - radius, center + radius)
    body <- flags(chip, x$chr, left, right, has_body)
    result$tss <- center
    result$strand <- ifelse(forward, "+", "-")
    result$has_body_window <- has_body
    result <- bind_cols(result, setNames(promoter, paste0("promoter_",names(promoter))),
                        setNames(body, paste0("body_",names(body))))
    close <- far <- rep(TRUE, nrow(x))
  } else {
    query <- GRanges(x$chr, IRanges(x$start + delta, x$end + delta))
    nearest <- distanceToNearest(query, known_starts)
    distance <- rep(NA_real_, nrow(x))
    distance[queryHits(nearest)] <- mcols(nearest)$distance
    result$distance_to_tss <- distance
    promoter <- body <- full
    close <- !is.na(distance) & distance <= radius
    far <- !close
  }
  result$chromatin_state <- case_when(
    close & promoter$H3K4me3_overlap & !promoter$H3K27me3_overlap ~ "Active_Promoter",
    close & promoter$H3K27me3_overlap & !promoter$H3K27ac_overlap ~ "Repressed_Promoter",
    promoter$Bivalent_overlap ~ "Bivalent_Promoter",
    far & body$H3K27me3_overlap ~ "Polycomb",
    far & body$H3K27ac_overlap ~ "Active_Enhancer",
    far & body$H3K4me1_overlap & !body$H3K27ac_overlap & !body$H3K27me3_overlap ~ "Poised_Enhancer",
    TRUE ~ "Unmarked")
  result
}

# 5. Hold the DNA calls fixed and change only the placement of the
# ranges. The broad chromatin class can stay unchanged even if one
# component overlap moves.
sensitivity <- list()
for (age in names(releases)) {
  reported <- load_marks(age, FALSE)
  converted <- load_marks(age, TRUE)
  for (mark in if (age == "P12") c("mc", "hmc") else "mc") {
    label <- paste(age, mark, sep = "_")
    x <- filter(gene_sets[[label]], significant)
    original <- assign_state(x, age, reported, FALSE)
    revised <- assign_state(x, age, converted, TRUE)
    if (mark == "hmc") original$hmc_direction <- ifelse(original$mod_difference > 0, "5hmC increase", "5hmC decrease")
    category <- original %>% group_by(chromatin_state, direction) %>%
      summarise(count = n(), mean_mc_change = mean(mod_difference)*100,
                median_mc_change = median(mod_difference)*100, .groups = "drop") %>%
      tidyr::pivot_wider(names_from = direction, values_from = c(count, mean_mc_change, median_mc_change))
    if (mark == "hmc") names(category) <- sub("_mc_", "_hmc_", names(category))
    saveRDS(original, file.path(out, paste0(label, "_original.rds")))
    saveRDS(revised, file.path(out, paste0(label, "_bed.rds")))
    write_precise(category, file.path(out, paste0(label, "_classes.tsv")))
    affected <- grep("_overlap$|^chromatin_state$", names(original), value = TRUE)
    changes <- lapply(affected, function(k) {
      different <- original[[k]] != revised[[k]]
      data.frame(age, mark, field = k, tested = nrow(original), changed = sum(different))
    })
    sensitivity[[label]] <- bind_rows(changes)
    print(sensitivity[[label]])
    print(category)
  }
}
write_precise(bind_rows(sensitivity), file.path(out, "coordinate_sensitivity.tsv"))
cat("Saved historical gene classifications and coordinate sensitivity in", out, "\n")
