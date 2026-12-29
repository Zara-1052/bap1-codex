# 36_architecture/section_36h7_purkinje_dyads.R
# Do Purkinje neurons show the same developmental separation as the lab samples?
# Unit  one complete CpG dyad, then a supported matched megabase
# Inputs  36h4 selected CpGs, 01b lab fractions and 70b deposited strands
# Outputs  36_architecture/tables/{purkinje_dyads.rds,purkinje_regions.tsv,
#          purkinje_contrasts.tsv,purkinje_support.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36h7_purkinje_dyads.R

suppressPackageStartupMessages(library(data.table))
source("70_purkinje/strand_profiles.R")
source("36_architecture/external_windows.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
sites <- readRDS(file.path(out, "site_masks.rds"))
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs
samples <- readRDS(file.path(out, "omics.rds"))$metadata[mark == "hmc", sample_id]
groups <- list(P12control = 1:4, P12mut = 5:8, adultcontrol = 9:12, adultmut = 13:16)
age_fields <- c(p7 = "p7", adult = "wt")
modifications <- c(hmc = "h", mc = "m")
minimum <- 100L

# 36h7.1  Require both positions of the CpG in each merged track ----------
# Chapter 70b indexed the plus C and the adjacent G separately. Keep
# both bases in each age and each mark. Missing coverage is not a zero.
assignments <- observed <- coverage <- list()
for (ch in names(sites)) {
    lab <- read_sites(ch)
    pc <- pc_grid(ch)
    rows <- sites[[ch]]$row
    idx <- sites[[ch]]$idx
    stopifnot(identical(lab$pos, pc$pos), all(lab$common[rows]),
              identical(dimnames(lab$milli)[[2]], samples))
    values <- list()
    for (age in names(age_fields)) for (mark in names(modifications)) {
        strand <- pc$raw[rows, , age_fields[[age]], modifications[[mark]]]
        stopifnot(min(strand, na.rm = TRUE) >= -1e-6, max(strand, na.rm = TRUE) <= 1 + 1e-6)
        # Include tiny signed deviations already audited in 70b.
        values[[paste(age, mark, sep = "_")]] <- rowMeans(strand) * 100
    }

    # 36h7.2  On identical sites, estimate a separate lab mean per group --
    # The lab values are thousandths. Average the four pools in each
    # genotype and age before comparing these loci with Purkinje neurons.
    for (mark in c("mc","hmc")) for (group in names(groups)) {
        values[[paste(group, mark, sep = "_")]] <- rowMeans(lab$milli[rows, groups[[group]], mark]) / 10
    }
    complete <- complete.cases(as.data.table(values))
    assignments[[ch]] <- list(row = rows, idx = idx, complete = complete)
    coverage[[ch]] <- data.table(chrom = ch, retained = sum(complete), eligible = length(rows))
    table <- cbind(as.data.table(values), idx = idx)[complete]
    regions <- table[, c(lapply(.SD, mean), list(sites = .N)), keyby = idx]
    observed[[ch]] <- regions
    cat(ch, sum(complete), "of", length(rows), "dyads retain both strands at both ages\n")
}

# 36h7.3  Use age differences on identical genomic coordinates ------------
# The public contrast starts at P7. The corresponding lab comparison
# starts at P12. Age, cell type and measurement chemistry all differ.
regions <- rbindlist(observed)
print(summary(regions$sites))
regions <- regions[sites >= minimum]
ages <- list(purkinje = c("p7","adult"), control = c("P12control","adultcontrol"),
             mutant = c("P12mut","adultmut"))
for (mark in c("mc","hmc")) for (label in names(ages)) {
    terms <- paste(ages[[label]], mark, sep = "_")
    delta <- regions[[terms[2L]]] - regions[[terms[1L]]]
    set(regions, j = paste(label,"age",mark,sep = "_"), value = delta)
}
contrast <- external_contrasts(regions, pairs, setdiff(names(regions), c("idx","sites")))
print(contrast[grepl("age_hmc", metric)])
saveRDS(assignments, file.path(out, "purkinje_dyads.rds"))
write_precise(rbindlist(coverage), file.path(out, "purkinje_support.tsv"))
write_precise(regions, file.path(out, "purkinje_regions.tsv"))
write_precise(contrast, file.path(out, "purkinje_contrasts.tsv"))
cat("Saved independent Purkinje and cohort comparisons in", out, "\n")
