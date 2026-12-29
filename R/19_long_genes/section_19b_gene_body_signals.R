# 19_long_genes/section_19b_gene_body_signals.R
# What DNA and chromatin signals are measured inside each long gene?
# Unit    A full 1 kb tile inside a masked M10 gene, then a library × gene
# Inputs  19a genes, 03b tiles, 01b CpGs, 02a track order and one 02b track
# Outputs 19_long_genes/tables/intervals.tsv.gz, tile_checks.tsv and tile membership
# From research/R in mariner_env run   Rscript 19_long_genes/section_19b_gene_body_signals.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("19_long_genes/regions.R")
out <- "19_long_genes/tables"
genes <- read_long(file.path(out,"genes.tsv.gz"))
tracks <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv") %>% filter(role == "primary")
pools <- readRDS("01_measurements/tables/library_qc.rds")
fractions <- as.vector(rbind(paste0(pools$sample_id,"_mc"),paste0(pools$sample_id,"_hmc")))
diagnostic_track <- "adult_ub_ctrl_all_1"
grid <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
tile_bp <- 1000L

# 19b.1  Use only full tiles inside each gene
# Rounding inward avoids flanking DNA. A tile is discarded if either
# blacklist touches it, even where only some bases are affected.
interior <- genes %>% transmute(gid,chrom,start = ceiling(start/tile_bp)*tile_bp,
                                 end = floor(end/tile_bp)*tile_bp)
stopifnot(all(interior$end > interior$start))
print(head(interior))

# 19b.2  Compare one fully covered gene per chromosome with direct sums
# Follow the original single-precision storage of CpG fractions and of the
# unrounded full-window estimate. The BigWig grid integrates supported bp.
check_gene <- function(gene,nref,ncg,rates,signal) {
  site <- read_sites(gene$chrom)
  within <- site$pos >= gene$start & site$pos < gene$end
  measured <- within & site$common
  stopifnot(sum(within) == nref,sum(measured) == ncg)
  values <- float32(site$milli[measured, , ,drop = FALSE]/1000)
  average <- float32(as.numeric(t(apply(values,c(2,3),mean))))
  cg_error <- max(abs(average-rates))
  direct <- signal_mean(read_track(gene$chrom,diagnostic_track,grid),gene$start,gene$end)
  error <- abs(direct-signal)
  if (cg_error >= 2e-7 || error >= 1e-5) {print(gene);stop("Direct sum failed")}
  data.frame(gid = gene$gid,chrom = gene$chrom,n = ncg,CG_error = cg_error,track = diagnostic_track,error)
}

# 19b.3  Mean chromatin intensity weights every tile equally
# Mean DNA fraction weights each tile by its number of common CpGs. A tile
# with no CpGs contributes to chromatin and genomic width but not DNA.
measure_genes <- function(chr) {
  local <- interior[interior$chrom == chr, ]
  tiles <- read_tiles(chr)
  stopifnot(all(tiles$chrom == chr),all(tiles$start == (seq_len(nrow(tiles))-1L)*tile_bp))
  masks <- mask_flags(tiles)
  keep <- masks$clean & tiles$end-tiles$start == tile_bp
  eligible <- tiles[keep, ]
  overlap <- overlap_widths(local,eligible)
  stopifnot(all(overlap$weights@x == tile_bp))
  indicator <- overlap$weights/tile_bp
  nref <- as.numeric(indicator %*% eligible$nref)
  ncg <- as.numeric(indicator %*% eligible$ncg)
  dna <- as.matrix(eligible[fractions])
  stopifnot(all(rowSums(is.finite(dna)) == ifelse(eligible$ncg == 0,0L,length(fractions))))
  dna[eligible$ncg == 0, ] <- 0
  rates <- divide_supported(as.matrix(indicator %*% (dna*eligible$ncg)),ncg)
  signal <- divide_supported(as.matrix(indicator %*% as.matrix(eligible[tracks$track])),overlap$width/tile_bp)
  stopifnot(all(is.finite(signal[overlap$width > 0, ])))
  full <- which(overlap$width == local$end-local$start & ncg >= 100)
  check <- NULL
  if (length(full)) {
    i <- full[1]
    check <- check_gene(local[i, ],nref[i],ncg[i],rates[i, ],signal[i,diagnostic_track])
  }
  # Keep the genomic starts of the contributing tiles, so one gene can
  # be followed back to its 03b matrix without regenerating any assay.
  map <- Matrix::summary(indicator)
  membership <- data.frame(gid = local$gid[map$i],chrom = chr,start = eligible$start[map$j],
                           ncg = eligible$ncg[map$j])
  result <- data.frame(gid = local$gid,nref,ncg,valid_bp = overlap$width,
    frac = overlap$width/genes$length[match(local$gid,genes$gid)],rates,signal,check.names = FALSE)
  cat(chr,nrow(local),"genes,",sum(keep),"eligible tiles,",nrow(membership),"gene-tile overlaps\n")
  list(data = result,check = check,membership = membership)
}
by_chr <- lapply(sort(autosomes,method = "radix"),measure_genes)
combined <- bind_rows(lapply(by_chr,"[[","data"))
combined <- combined[match(genes$gid,combined$gid), ]
stopifnot(identical(combined$gid,genes$gid))
write_long(combined,file.path(out,"intervals.tsv.gz"),digits = 10L)
write_long(bind_rows(lapply(by_chr,"[[","check")),file.path(out,"tile_checks.tsv"))
write_long(bind_rows(lapply(by_chr,"[[","membership")),file.path(out,"gene_tiles.tsv.gz"))
cat(sum(combined$frac > .5 & combined$ncg >= 100),"genes with >50% coverage and >=100 common CpGs\n")
