# 41_development/section_41e_distal_sites.R
# Which Zic and DNase sites are far from promoters, and which exclusions matter?
# Unit: one autosomal Minto peak or reciprocal Frank summit.
# Inputs: 41a supplement 2, 41d external summits, 03a vM25 genes and islands,
# plus chapter 03 masks, CTCF peaks and motifs.
# Outputs: 41_development/tables/{zic,frank}/anchors.rds, zic_exclusions.rds.
# Working directory: research/R
# Rscript 41_development/section_41e_distal_sites.R

suppressPackageStartupMessages(library(dplyr))
source("shared/external_sites.R")
tables <- "41_development/tables"
mariner <- file.path(Sys.getenv("BAP1_REPOS", "/data2/codex/repos"), "mariner_hi-c")
autosomes <- paste0("chr", 1:19)
for (panel in c("zic","frank")) dir.create(file.path(tables,panel), showWarnings = FALSE)
data.table::setDTthreads(2L)
landmarks <- external_landmarks(mariner)
published <- readRDS(file.path(tables, "minto_2_0.rds"))
mm9 <- readRDS(file.path(tables, "frank_mm9.rds"))
mapped <- readRDS(file.path(tables, "mm10_frank.rds"))

# 1. Multiple overlapping DHS rows may give the same Zic measurement.
# Collapse only if all ten fields agree. Retain the expanded rows in 41a.
peak_rows <- published %>%
  transmute(chrom = Chr, start = Start, end = End, zic_class = Label, width = Size,
            zic_p7 = `Avg Norm Reads (Early)`, zic_p60 = `Avg Norm Reads (Late)`,
            dhs_labels = na_if(`Sig Label (DNAse)`, "NA"),
            ac_labels = na_if(`Sig Label (H3K27ac)`, "NA"), motif = `Zic Motif Category`)
unique_zic <- distinct(peak_rows)
stopifnot(!anyDuplicated(unique_zic[c("chrom","start","end")]), all(unique_zic$end - unique_zic$start == unique_zic$width))
cat(nrow(peak_rows), "rows,", nrow(unique_zic), "unique Zic peaks\n")
print(count(unique_zic, zic_class))
print(filter(peak_rows, duplicated(peak_rows)) %>% head(3))
conflicts <- filter(unique_zic, (zic_class == "Early" & zic_p7 <= zic_p60) |
                                 (zic_class == "Late" & zic_p60 <= zic_p7))
if (nrow(conflicts)) {print(head(conflicts)); stop("Check published stage direction")}
excluded <- filter(unique_zic, !chrom %in% autosomes | is.na(zic_class))
saveRDS(excluded, file.path(tables,"zic_exclusions.rds"))

# 2. Static is a published differential label. A missing overlap is absent.
# Keep conflicts, including a call beside a missing call, as mixed.
overlap_label <- function(labels) {
  values <- unique(labels)
  collapsed <- vapply(strsplit(values, ",", fixed = TRUE), function(pieces) {
    if (all(is.na(pieces))) return("absent")
    labels <- unique(trimws(pieces))
    stopifnot(all(labels %in% c("Early","Late","Static","NA")))
    if (length(labels) == 1 && labels != "NA") labels else "mixed"
  }, "")
  collapsed[match(labels, values)]
}
zic <- unique_zic %>% filter(chrom %in% autosomes, !is.na(zic_class)) %>%
  mutate(center = (start + end) %/% 2, zic_key = paste0(chrom, ":", start, "-", end),
         dhs_class = overlap_label(dhs_labels), ac_class = overlap_label(ac_labels),
         zic_log_change = log2((zic_p60 + 1) / (zic_p7 + 1)),
         zic_log_mean = log2((zic_p60 + zic_p7) / 2 + 1))

# 3. For both panels compare the center with every GENCODE gene start.
# Island and CTCF overlap use 401 bp. The artifact test spans 4,001 bp,
# with an additional full-peak exclusion for Zic.
position_flags <- function(sites) {
  core <- around_center(sites, 200L)
  distance <- distance_to_tss(sites, landmarks$all_genes)
  island <- overlaps_bed(core, landmarks$cgi)
  data.frame(tss_dist = distance, cgi = island,
             ctcf = overlaps_bed(core, landmarks$ctcf),
             ctcf_motif = overlaps_bed(core, landmarks$motif),
             distal = distance > 2000 & !island)
}
zic <- bind_cols(zic, position_flags(zic))
zic$active <- zic$ac_class %in% c("Late", "Early", "Static")
zic$clean <- artifact_overlap(around_center(zic, 2000L), landmarks)$clean &
             artifact_overlap(zic, landmarks)$clean
print(zic %>% filter(clean) %>% count(zic_class, distal))
saveRDS(zic, file.path(tables, "zic/anchors.rds"))

# 4. The Frank set starts with a different genomic universe. Retain all rank
# digits in 41d, then reproduce the nine-digit exchange table used for annotation.
stopifnot(all(mm9$chrom == mapped$mm9_chrom), all(mm9$center == mapped$mm9_center))
rank_fields <- grep("_r[123]$", names(mm9), value = TRUE)
mm9[rank_fields] <- lapply(mm9[rank_fields], function(x) as.numeric(sprintf("%.9g", x)))
frank <- bind_cols(select(mm9, -chrom, -center), mapped) %>%
  filter(ok401, chrom %in% autosomes) %>% mutate(start = center - 200L, end = center + 201L)
stopifnot(!anyDuplicated(frank[c("chrom","center")]))
frank <- bind_cols(frank, artifact_overlap(around_center(frank, 2000L), landmarks), position_flags(frank))

# 5. For an isolated center, neither adjacent center can share the 4,001 bp
# window. The no-Zic comparison excludes both public sources of Zic calls.
frank$isolated <- FALSE
for (chr in autosomes) {
  idx <- which(frank$chrom == chr)
  sorted <- idx[order(frank$center[idx])]
  gap <- diff(frank$center[sorted])
  frank$isolated[sorted] <- c(Inf, gap) > 4000 & c(gap, Inf) > 4000
}
frank$any_zic <- overlaps_bed(frank, zic)
frank$no_zic <- !frank$any_zic & frank$zic_class == "Neither"
print(frank %>% filter(clean, distal) %>% group_by(ac_class) %>%
        summarise(all = n(), isolated = sum(isolated), no_zic = sum(no_zic)))
saveRDS(frank, file.path(tables, "frank/anchors.rds"))
cat("Two independent reference definitions saved under", tables, "\n")
