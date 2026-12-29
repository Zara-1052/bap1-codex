# 66_noncg/section_66e3_core_counts.R
# How many measurements contribute to a central gene or peak interval?
# Unit  an interval, a particular pilot library and one reference triplet
# Inputs  66e1 row table and 66e2 chromosome-specific observations
# Outputs  66_noncg/tables/{pilot_core.h5,pilot_core_selected.rds}
# Working directory  research/R. Rscript 66_noncg/section_66e3_core_counts.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_measurements.R")
setDTthreads(1L)
out <- "66_noncg/tables"
regions <- readRDS(file.path(out, "pilot_regions.rds"))
contexts <- c("CAC","CA","CY","CH")
features <- c("gene","K119ub","GST401","GSTbroad")

# 66e3.1  Reassemble the observations in the original interval order -------
# The first dimension is the interval. The other two are library and
# sequence context, so overlapping genomic intervals remain separate rows.
core <- pilot_zone(regions,"core")
gene <- which(regions$gene_name == "Xkr4")
print(core$n[gene, , ])
print(core$m[gene, , ])
f <- reticulate::import("h5py", convert = FALSE)$File(file.path(out,"pilot_core.h5"), "w")
attrs <- f$attrs
attrs$`__setitem__`("labels", as.list(context_names))
attrs$`__setitem__`("track_names", as.list(pilot_tracks))
attrs$`__setitem__`("regions_sha256", digest::digest(file = file.path(out,"pilot_regions.rds"), algo = "sha256"))
write_region_matrix(f, "row", regions$row, "int32")
write_region_matrix(f, "n", core$n, "int32")
write_region_matrix(f, "m", core$m, "float64")
f$close()

# 66e3.2  Save a smaller table for the four most-used region definitions
# The sum of measured fractions is the numerator before multiplying by
# 100. Keep missing-context denominators at zero for subsequent filtering.
take <- regions$feature %in% features
selected <- regions[take, .(row,chr,start,end,feature,group,gene_id,gene_name,Fold,FDR,n_gene,cre,black)]
for (context in contexts) {
    n <- sum_context(core$n, context)[take, ]
    m <- sum_context(core$m, context)[take, ]
    for (id in pilot_tracks) {
        fields <- paste(id, context, c("n","sum"), sep = "_")
        selected[, (fields) := .(n[, id], m[, id])]
    }
}
saveRDS(selected, file.path(out, "pilot_core_selected.rds"))
print(selected[gene_name == "Xkr4", .(row, chr, start, end, emseq_ctrl_3139_CAC_n, emseq_ctrl_3139_CAC_sum)])
cat("Saved", nrow(selected), "focus intervals and", nrow(regions), "core measurement rows in", out, "\n")
