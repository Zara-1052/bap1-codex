# 38_gene_contacts/section_38b_contact_support.R
# In which 5 kb bins can we measure both competing contacts?
# Unit  one mm10 autosomal bin in each P13 and adult Hi-C library
# Inputs  32a and 32b maps, the three original blacklists and 38a's expanded mask
# Outputs  tables/{map_support.rds,maps.tsv,mutant_maps.tsv}
# Working directory  research/R. Rscript 38_gene_contacts/section_38b_contact_support.R

source("38_gene_contacts/sites.R")
source("32_promoters/cooler.R")
source("shared/precision.R")
maps <- "32_promoters/tables"
out <- gene_table_dir
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
sources <- fread(file.path(maps, "cooler_sources.tsv"))
sources[, library := paste(age, sample, sep = "_")]
controls <- paste0(rep(c("P13", "adult"), each = 3L), "_ctrl_M", rep(1:3, 2))
mutants <- sub("ctrl", "mut", controls)
libraries <- c(controls, mutants)
stopifnot(setequal(libraries, sources$library))
bin_bp <- 5000L
depth_range <- c(.2, 4)
original_beds <- c("250123blacklist.bed", "mm10-blacklist.v2.bed", "cre_artifact_blacklist.bed")
dna_mask <- fread(file.path(out, "mask.tsv.gz"))

# 38b.1  Reject bins intersecting either mask --------------------------------
# The contact table includes the full final 5 kb interval, even when that
# interval extends past the chromosome. A genic interval must fit inside a gene.
mask <- rbindlist(lapply(original_beds, function(name) {
    fread(file.path(mariner, "tads", name), header = FALSE, select = 1:3,
          col.names = c("chrom", "start", "end"))
}))
depth_path <- function(id) file.path(maps, "maps", paste0(id, "_coverage.rds"))
bins <- readRDS(depth_path(controls[1]))[, .(chrom, start, end = start + bin_bp)]
bins <- bins[order(match(chrom, autosomes), start)]
stopifnot(!anyDuplicated(bins, by = c("chrom", "start")))
bins[, original := !overlaps_bed(bins, mask[chrom %in% autosomes])]
bins[, clean := original & !overlaps_bed(bins, dna_mask[chrom %in% autosomes])]
print(bins[, .(n = .N, original = sum(original), expanded = sum(clean)), by = chrom])

# 38b.2  Put each divisive factor back on its own genomic coordinate ---------
# Cooler stores chromosomes in file order, which differs from numeric order.
# Check against the actual file here, then join by chromosome and start.
ice_by_bin <- function(id) {
    path <- sources[library == id, path]
    h <- open_cooler(path)
    on.exit(h$close())
    index <- cooler_index(h, bin_bp)
    chr <- index$chromosomes[cooler_values(h[["bins/chrom"]]) + 1L]
    pos <- cooler_values(h[["bins/start"]])
    keep <- chr %in% autosomes
    ice <- readRDS(file.path(maps, "ice", paste0(id, "_ice.rds")))
    counts <- readRDS(depth_path(id))
    stopifnot(length(ice) == length(pos), all(chr[keep] == counts$chrom), all(pos[keep] == counts$start))
    # Exclude short-range (<20 kb) and trans contributions to the depth test.
    counts[, depth := mid + far]
    counts[, relative_depth := depth / median(depth), by = chrom]
    counts[, divisor := ice[keep]]
    counts[, usable := is.finite(divisor) & divisor > 0 &
               relative_depth >= depth_range[1] & relative_depth <= depth_range[2]]
    counts[, weight := fifelse(usable, 1 / divisor, 0)]
    counts
}
example <- ice_by_bin(controls[1])
print(example[chrom == "chr9" & start >= 34485000L][1:4])

# 38b.3  Require the central and neighboring bins on each axis --------------
# The primary comparison has six control maps. A separate sensitivity will
# require all twelve. A zero weight marks an unusable bin, not a zero count.
qc <- list()
for (id in libraries) {
    tab <- if (id == controls[1]) example else ice_by_bin(id)
    location <- tab[bins, on = .(chrom, start), which = TRUE]
    stopifnot(!anyNA(location), !anyDuplicated(location), length(location) == nrow(tab))
    rho <- tab[usable == TRUE, cor(divisor, relative_depth, method = "spearman")]
    if (!is.finite(rho) || rho <= .8) stop("Unexpected depth vs ICE correlation for ", id)
    set(bins, j = id, value = tab$weight[location])
    qc[[id]] <- data.table(sample = id, all = nrow(tab), eligible = sum(tab$usable), weight_depth_rho = rho)
}
bins[, valid := clean & rowSums(.SD > 0) == length(controls), .SDcols = controls]
bins[, valid_all := valid & rowSums(.SD > 0) == length(mutants), .SDcols = mutants]
supported_patch <- function(x) x & shift(x, fill = FALSE) & shift(x, type = "lead", fill = FALSE)
bins[, safe3 := supported_patch(valid), by = chrom]
bins[, safe3_all := supported_patch(valid_all), by = chrom]
print(rbindlist(qc))
print(bins[, .(n = .N, one = sum(valid), patch = sum(safe3), mutant_patch = sum(safe3_all))])
write_precise(rbindlist(qc[controls]), file.path(out, "maps.tsv"))
write_precise(rbindlist(qc[mutants]), file.path(out, "mutant_maps.tsv"))
saveRDS(bins, file.path(out, "map_support.rds"))
cat("Saved control and common support in", out, "\n")
