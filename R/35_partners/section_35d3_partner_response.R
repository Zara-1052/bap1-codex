# 35_partners/section_35d3_partner_response.R
# Which of two equally distant neighbors has the more similar adult response?
# Unit  a genomic triple, aggregated first by center and then by chromosome
# Inputs  35d1 paired measurements and 35d2 selections for all five Hi-C panels
# Outputs  35_partners/tables/choice_{panel}.tsv, choice_chrom_{panel}.tsv.gz,
#          choices/{panel}_exact*.tsv and choices/early_distances.tsv
# Working directory  research/R. Rscript 35_partners/section_35d3_partner_response.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/choice_effects.R")
out <- "35_partners/tables"
folder <- file.path(out,"choices")
d <- readRDS(file.path(out,"responses.rds"))
selected <- strsplit(Sys.getenv("CHOICE_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(selected %in% panels$tag))

# 35d3.1  Compare all distances at the first eligible early control anchor
# The weights in this example sum to one. An exact tie in molecular
# similarity counts as half a win in the affected direction.
if ("P13_ice_ctrl" %in% selected) {
    sample <- readRDS(choice_path("P13_ice_ctrl","chr1"))
    first <- sample$links$center[which(sample$keep$twofold)[1L]]
    locations <- sample$links[sample$keep$twofold & center == first]
    comparison <- partner_errors(locations,d$fraction_b1,d$fraction_b2)
    example <- data.table(chrom = "chr1",start = d$start[first], distance_kb = 25L*locations$distance,
        left = d$start[locations$left],right = d$start[locations$right],prefer_right = locations$prefer_right,
        weight = 1/nrow(locations),as.data.table(comparison))
    print(head(example))
    stopifnot(abs(sum(example$weight) - 1) < 1e-12)
    write_precise(example,file.path(folder,"early_distances.tsv"))
}

# 35d3.2  Distinguish the unweighted comparison from the center average --
# The two error directions use different biological pools at the anchor
# and neighbor. A separate sign exchange within males estimates a
# balanced alternative unrelated to the pooled genotype contrast.
for (panel in selected) {
    results <- list()
    for (ch in sort(chromosomes,method = "radix")) {
        sets <- readRDS(choice_path(panel,ch))
        results[[ch]] <- chromosome_choices(d,sets,ch)
        cat(panel,ch,nrow(results[[ch]]),"measurements\n")
    }
    by_chr <- rbindlist(results)
    group_sizes <- unique(by_chr[, .N, by = .(subset,outcome)]$N)
    draws <- setNames(lapply(group_sizes,function(n) chromosome_draws(seq_len(n),3000L,921L)),as.character(group_sizes))
    estimates <- by_chr[, summarize_choices(.SD,draws),by = .(subset,outcome)]
    setorder(estimates,subset,outcome)
    print(estimates[subset == "twofold", .(outcome,triples,anchors,win_fraction,win_low,win_high,mae_saved)])
    saveRDS(draws,file.path(folder,paste0(panel,"_draws.rds")))
    write_precise(by_chr[!startsWith(subset,"exact_")],file.path(out,paste0("choice_chrom_",panel,".tsv.gz")))
    write_precise(estimates[!startsWith(subset,"exact_")],file.path(out,paste0("choice_",panel,".tsv")))

    # 35d3.3  Repeat the four PC1-dependent restrictions in thousandths --
    # All primary twofold and boundary comparisons remain unchanged.
    # Compare the exact sign and difference rules wherever they apply.
    subset <- estimates[startsWith(subset,"exact_")]
    subset[, subset := sub("^exact_","",subset)]
    contrast <- merge(subset,estimates,by = c("subset","outcome"),suffixes = c("_exact","_source"))
    stopifnot(nrow(subset) == nrow(contrast))
    contrast[, c("delta_triples","delta_win","delta_mae") :=
        .(triples_exact - triples_source,win_fraction_exact - win_fraction_source,mae_saved_exact - mae_saved_source)]
    write_precise(contrast,file.path(folder,paste0(panel,"_exact.tsv")))
    write_precise(by_chr[startsWith(subset,"exact_")],file.path(folder,paste0(panel,"_exact_chrom.tsv")))
    cat("Saved estimates and chromosome contrasts for",panel,"\n")
}
