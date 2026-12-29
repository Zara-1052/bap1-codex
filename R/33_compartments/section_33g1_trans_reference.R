# 33_compartments/section_33g1_trans_reference.R
# What does affinity for A mean when the genotype can change PC1?
# Unit  one 100 kb reference bin on an autosome
# Inputs  31b PC1, 32b map totals, 32e masks, 33a joint profiles, 12 lab Coolers
# Outputs  33_compartments/tables/{trans_panels.rds,trans_reference.tsv.gz,
#          early_partner_reference.tsv.gz,trans_sources.tsv}
# Working directory  research/R. Rscript 33_compartments/section_33g1_trans_reference.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("33_compartments/trans_partners.R")
source("32_promoters/region_marks.R")
source("33_compartments/trajectory_measures.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repo <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
cool <- file.path(lab, "hic/cool/cooltools/mark_saddle")
individual <- file.path(cool, "dev_comparison/data/replicate_validation/coolers/100kb")
merged <- file.path(cool, "adult/data/coolers")
mask <- readRDS("32_promoters/tables/contact_mask.rds")
size_table <- fread(file.path(repo, "peaks/mm10.chrom.sizes"), header = FALSE, col.names = c("chrom", "bp"))
sizes <- setNames(size_table$bp, size_table$chrom)
depth <- fread("32_promoters/tables/map_depth.tsv")

# 33g1.1  Require moderate balancing weights in every participating library
# The original 100 kb maps and the 5 kb inputs must have the same total
# contacts. Match the coordinates separately because chromosome order varies.
depth[, id := paste(age, sample, sep = "_")]
depth <- depth[match(pc_fields, id)]
depth[, file := file.path(individual, age, paste0(sample, ".100kb.cool"))]
read_support <- function(file, total) {
    map <- open_cooler(file)
    on.exit(map$close())
    stopifnot(cooler_index(map, 100000L)$total == total)
    bins <- trans_grid(map, sizes)
    middle <- bins[chrom %in% autosomes, median(weight, na.rm = TRUE)]
    bins[, use := is.finite(weight) & weight >= middle * .2 & weight <= middle * 5]
    bins
}
grids <- lapply(seq_len(nrow(depth)), function(i) read_support(depth$file[i], depth$total[i]))
keys <- grids[[1]][, .(chrom, b100, start, end)]
for (x in grids) stopifnot(identical(x[, .(chrom, b100, start, end)], keys))
clean <- keys$chrom %in% autosomes & !overlaps_bed(keys, mask)
support <- vapply(grids, function(grid) grid$use, logical(nrow(keys)))
colnames(support) <- depth$id
all_ages <- clean & rowSums(support) == ncol(support)
early_only <- clean & rowSums(support[, depth$age == "P13"]) == 6L
print(data.table(all_ages = sum(all_ages), early_only = sum(early_only)))
older <- data.table(id = c("ctrl","mut"), file = file.path(merged, c("ctrl_100kb.cool", "mut_100kb.cool")))
sources <- rbindlist(list(depth[, .(id, file)], older))
sources[, sha256 := vapply(file, function(p) digest::digest(file = p, algo = "sha256"), "")]
write_precise(sources, file.path(out, "trans_sources.tsv"))

# 33g1.2  Three partner definitions distinguish three questions ------------
# Figure 4I used the sign of adult control PC1 at each 100 kb parent.
# Give every 25 kb child the same weight and retain compensated summation
# because the sign of a near-zero mean can alter membership.
group_pc1 <- function(d, fields) {
    group <- d[, .GRP, by = trans_key]
    id <- group[d, on = trans_key, GRP]
    index <- order(id, method = "radix")
    totals <- group_totals(id[index], as.matrix(d[index, ..fields]), nrow(group))
    cbind(group[, ..trans_key], as.data.table(totals / tabulate(id, nrow(group))))
}
adult <- homer_samples("adult")
adult[, b100 := start %/% 100000L]
original <- group_pc1(adult, "ctrl")
original[, A := ctrl > 0]

# Stable A and B require pooled PC1 beyond ±0.25 at both ages with at
# least three common child bins. Keep a second definition by acetylation.
pc1 <- readRDS(file.path(out, "pc1_bins.rds"))
p <- group_pc1(pc1, c("P13_ctrl", "P13_mut", "adult_ctrl", "adult_mut"))
setnames(p, c("P13_ctrl", "P13_mut"), c("early_ctrl", "early_mut"))
peaks <- pc1[, .(n = .N, early_ac = sum(P13_ac_bp), adult_ac = sum(adult_ac_bp)), by = trans_key]
p <- merge(p, peaks, by = trans_key, sort = FALSE)
stable <- p[keys[all_ages], on = trans_key, nomatch = NULL][n >= 3L]
stable <- stable[, .(chrom, b100, early_ctrl, early_mut, adult_ctrl, adult_mut, early_ac, adult_ac, n)]
e <- (stable$early_ctrl + stable$early_mut) / 2
a <- (stable$adult_ctrl + stable$adult_mut) / 2
stable[, `:=`(A = e > .25 & a > .25, B = e < -.25 & a < -.25,
             active = early_ac > 0 & adult_ac > 0, depleted = early_ac == 0 & adult_ac == 0)]
print(stable[, .(total = .N, A = sum(A), B = sum(B), active = sum(active), depleted = sum(depleted))])

# A stricter prediction exercise avoids all adult outcomes when defining
# the panels. Here A/B mean early acetylation present/absent. The other
# two classes indicate a protein-coding start site present/absent.
ac <- read_contact_bed(file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/P12/P12_K27ac_ctrl.bed"))
genes <- fread(file.path(repo, "abc/reference/mm10_tss.bed"))
setnames(genes, "#chr", "chrom")
early <- keys[early_only]
early[, A := overlaps_bed(early, ac)]
early[, active := overlaps_bed(early, genes[gene_type == "protein_coding"])]
early <- early[, .(chrom, b100, A, B = !A, active, depleted = !active)]
print(early[, .(total = .N, acetylated = sum(A), start = sum(active))])
saveRDS(list(sizes = sizes, support = support, bins = keys, clean = clean,
              original = original, stable = stable, early = early),
        file.path(out, "trans_panels.rds"))
write_precise(stable, file.path(out, "trans_reference.tsv.gz"))
write_precise(early[, .(chrom, b100, K27ac = A, no_K27ac = B, coding_TSS = active, no_coding_TSS = depleted)],
              file.path(out, "early_partner_reference.tsv.gz"))
cat("Saved adult control, joint and P12-only partner definitions in", out, "\n")
