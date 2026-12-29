# 39_contact_reviews/section_39i1_contact_preference.R
# How much of the contact change exceeds a shift in total endpoint counts?
# Unit  one chromatin panel, distance band, and library under a fixed mask
# Inputs  39g2 panel opportunities and 39h2 raw and balanced chromosome blocks
# Outputs  39_contact_reviews/tables/{by_library.tsv,library_omissions.rds,
#          group_ranges.tsv,P13_without_mut_M3.tsv,panel_libraries.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39i1_contact_preference.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
folder <- file.path(out,"panel_blocks")
support <- fread(file.path(out,"support.tsv"))
keys <- c("sample","panel","scheme","band")
depth <- fread("37_nuclear/tables/lab25_depth.tsv")
blocks <- audits <- list()
for (id in review_samples) {
    b <- fread(file.path(folder,paste0(id,"_blocks.tsv.gz")))
    fit <- fread(file.path(folder,paste0(id,"_fits.tsv")))
    stopifnot(nrow(fit) == 114L, max(fit$worst) < 2e-6, max(fit$total_error) < 1e-7,
        all(b$sample == id), nrow(b) == 5928L, !anyDuplicated(b, by = c(keys,"chr_a","chr_b")),
        all((b$chr_a != b$chr_b) == (b$band == "trans")))
    blocks[[id]] <- b
    audits[[id]] <- fread(file.path(folder,paste0(id,"_verify.tsv")))
}
records <- rbindlist(blocks)
audit <- rbindlist(audits)
old <- depth[match(audit$sample,sample)]
stopifnot(all(audit$count == old$total), all(audit$cis == old$cis), all(audit$nnz == old$pixels))
write_precise(audit, file.path(out,"panel_libraries.tsv"))

# 39i1.1  Follow an adult control's long-range Polycomb contacts -----------
# O includes every measured read. U accounts for pairs at that offset.
# M also accounts for the endpoints' total contact counts at that range.
example <- records[sample == "adult_ctrl_M1" & panel == "hub" & scheme == "balanced" & band == "long"]
print(example[1:3, .(chr_a,n_pairs,observed,uniform,conditional)])
case <- example[, .(O = sum(observed), U = sum(uniform), M = sum(conditional))]
case[, `:=`(enrichment = log2(O/U), margins = log2(M/U), preference = log2(O/M))]
print(case)

# 39i1.2  Omit every contact involving one chromosome at a time -----------
# Recalculate each log ratio from the totals across the remaining blocks.
# Within a chromosome pair, the fitted expectation never uses other pairs.
all <- list()
for (ch in c("none",autosomes)) {
    kept <- records[chr_a != ch & chr_b != ch]
    sums <- kept[, .(observed = sum(observed), uniform = sum(uniform),
                     conditional = sum(conditional), n_pairs = sum(n_pairs)), keyby = keys]
    sums[, omit := ch]
    all[[ch]] <- contact_ratios(sums)
}
by_library <- rbindlist(all)
by_library[, `:=`(age = sub("_.*$", "", sample), genotype = sub("^[^_]*_([^_]+)_.*$", "\\1", sample))]
full <- merge(by_library[omit == "none"], support, by = c("panel","band"), sort = FALSE)
stopifnot(all(full$n_pairs == full$pairs))
full[, pairs := NULL]
setorderv(full, keys)
write_precise(full, file.path(out, "by_library.tsv"))
saveRDS(by_library, file.path(out, "library_omissions.rds"))

# 39i1.3  Describe the observed library ranges on the ratio scale ----------
# Strong-site estimates at large distances can be entirely separated in
# these cohorts. Coverage suggests one P13 mutant differs in sex from
# the other P13 samples. Omit it in an additional descriptive sensitivity.
ranges <- full[scheme == "balanced" & panel %in% review_panels,
     .(min = 2^min(preference), mean = 2^mean(preference), max = 2^max(preference)),
     keyby = .(panel,band,age,genotype)]
print(ranges[panel == "hub" & band %in% c("long","trans")])
for (period in c("adult","P13")) for (distance in c("trans","long")) {
    v <- ranges[age == period & band == distance & panel == "hub"]
    stopifnot(v[genotype == "ctrl", min] > v[genotype == "mut", max])
}
p13 <- full[age == "P13" & sample != "P13_mut_M3" & panel == "hub"]
sensitivity <- p13[, .(ctrl = mean(preference[genotype == "ctrl"]), mut = mean(preference[genotype == "mut"]),
          control_n = sum(genotype == "ctrl"), mutant_n = sum(genotype == "mut")), keyby = .(band,scheme)]
stopifnot(all(sensitivity$control_n == 3L & sensitivity$mutant_n == 2L))
sensitivity[, pct := 100 * expm1(log(2) * (mut - ctrl))]
print(sensitivity)
write_precise(ranges, file.path(out,"group_ranges.tsv"))
write_precise(sensitivity, file.path(out,"P13_without_mut_M3.tsv"))
cat("Saved", nrow(full), "library summaries and", nrow(by_library)-nrow(full), "omissions in", out, "\n")
