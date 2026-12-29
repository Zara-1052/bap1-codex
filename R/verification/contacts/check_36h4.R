# Verify each dyad assignment a second way from the original unmerged
# BEDs and PC1 grid. Search the sorted starts and ends independently.
source("verification/contacts/architecture.R")
source("shared/formats.R")
checks <- lapply(c("sites.tsv.gz","within_regions.tsv"), verify_architecture)
masks <- readRDS(file.path(tables36, "site_masks.rds"))
read_original <- function(name) fread(file.path("../results/core", paste0(name, ".tsv.gz")))
genes <- read_original("genes")
coding <- genes[gene_type == "protein_coding"]
reg <- rbindlist(lapply(c("ac","atac","islands"), function(k) read_original(k)[, .(chrom, start, end)]))
bins <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet",
           c("clean","chrom","start","adult_ctrl","P13_ctrl","adult_mut","P13_mut","adult_change","P13_change")))
grid <- fread(file.path(original36, "reference.tsv.gz"), select = c("chrom","center","idx"))
matched <- fread(file.path(original36, "matched.tsv.gz"), select = c("form","gain_idx","loss_idx"))[form == "mid"]
for (ch in names(masks)) {
    old <- read_npz(file.path("/data2/codex/work/retained/cg", paste0(ch, ".npz")), c("pos","rates"))
    eligible <- rowSums(matrix(old$rates >= 0, nrow = length(old$pos))) == 32L
    ids <- grid[chrom == ch & center == 0L, idx] + (old$pos + 500000L) %/% 1000000L
    here <- bins[chrom == ch & clean == TRUE]
    local <- match(old$pos %/% 25000L, here$start %/% 25000L)
    selected <- which(eligible & !is.na(local) & ids %in% c(matched$gain_idx,matched$loss_idx))
    pos <- old$pos[selected]
    inside <- function(d, margin = 0L) {
        subset <- d[chrom == ch]
        findInterval(pos, sort(subset$start - margin)) > findInterval(pos, sort(subset$end + margin))
    }
    a <- inside(reg, 2000L)
    b <- inside(coding)
    s <- here[local[selected]]
    sign <- ifelse(ids[selected] %in% matched$gain_idx, 1,-1)
    f <- (s$adult_ctrl - s$P13_ctrl) * sign > 0 & (s$adult_mut - s$P13_mut) * sign > 0
    small <- abs(s$P13_change) < .1 & abs(s$adult_change) < .1
    prior <- list(row = selected, idx = ids[selected], all = rep(TRUE,length(pos)), reg = a, outside = !a,
                 coding = b, long = inside(coding[end - start >= 100000]), intergenic = !(a | b),
                 remote = !(a | inside(genes, 50000L)), follow = f, small = small, follow_small = f & small)
    current <- masks[[ch]]
    checks[[ch]] <- check_columns(c(current[c("row","idx")], current$masks), prior, ch)
}
write_comparisons(checks, "36h4.tsv")
