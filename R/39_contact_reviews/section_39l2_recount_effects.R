# 39_contact_reviews/section_39l2_recount_effects.R
# Which estimates can be recovered directly from the saved chromosome blocks?
# Unit  one age-specific genotype contrast in a single distance or mark group
# Inputs  39h2 panel counts, 39j2 loop counts and 39k1 chromatin summaries
# Outputs  39_contact_reviews/tables/{recount_panel_effects.tsv,
#          recount_loop_effects.tsv,recount_mark_effects.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39l2_recount_effects.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
files <- list.files(file.path(out,"panel_blocks"), pattern = "_M[123]_blocks[.]tsv[.]gz$", full.names = TRUE)
stopifnot(length(files) == 12L)
panels <- rbindlist(lapply(files,fread))[scheme == "balanced"]
loops <- fread(file.path(out,"loop_blocks.tsv.gz"))[scheme == "balanced" & panel == "both_PC" &
                                                  startsWith(sample,"adult_")]
marks <- fread(file.path(out,"marks_by_library.tsv"))

# 39l2.1  Recompute contact ratios before reading any saved contrast -------
# Use only the three raw sums per library. Each ratio requires all six
# biological observations in that age. Rebuild the original portable
# comparison independently of the model-fitting and plotting scripts.
recount <- function(blocks, labels) {
    totals <- blocks[, .(O = sum(observed), U = sum(uniform), M = sum(conditional)), by = c("sample",labels)]
    totals[, `:=`(genotype = sub("^[^_]*_([^_]+)_.*$","\\1",sample),
                 comparison = sub("_.*$","",sample), enrichment = log2(O/U), margins = log2(M/U),
                 preference = log2(O/M))]
    ratios <- melt(totals, id.vars = c("sample",labels,"genotype","comparison"),
              measure.vars = c("enrichment","margins","preference"),variable.name = "metric",
              variable.factor = FALSE)
    stopifnot(all(ratios[, .N,by = c(labels,"metric","genotype","comparison")]$N == 3L))
    ratios[, .(delta_log2 = mean(value[genotype == "mut"]) - mean(value[genotype == "ctrl"])),
                      by = c(labels,"metric","comparison")]
}
main <- recount(panels,c("panel","band"))
short <- recount(loops,c("panel","selection"))
print(main[panel == "hub" & metric == "preference"])
print(short)

# 39l2.2  Recheck the fixed-date result through genotype means -------------
# Balanced dates give the same coefficient as this pooled point
# estimate. This equality does not apply to its standard error.
marks[assay == "pc1", rebuilt := top - other]
marks[assay != "pc1", rebuilt := log2(top/other)]
stopifnot(max(abs(marks$rebuilt - marks$value)) < 1e-9)
signal <- marks[, .(delta = mean(rebuilt[condition == "mut"]) - mean(rebuilt[condition == "ctrl"])),
                by = .(assay,stage,reference,mask)]
stopifnot(nrow(main) == 312L,nrow(short) == 6L,nrow(signal) == 20L)
write_precise(main,file.path(out,"recount_panel_effects.tsv"))
write_precise(short,file.path(out,"recount_loop_effects.tsv"))
write_precise(signal,file.path(out,"recount_mark_effects.tsv"))
cat("Saved",nrow(main),"panel,",nrow(short),"loop and",nrow(signal),"mark checks in",out,"\n")
