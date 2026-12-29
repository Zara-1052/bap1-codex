# 29_me1_design/section_29md21_peak_provenance.R
# Which earlier peak lists and individual sample tracks agree best with the generic H3K27me3 files?
# Unit    one peak at least 400 bp long on a held chromosome, after both blacklist filters
# Inputs  29md20 measured_peaks.rds and 29a8 peak and library keys
# Outputs 29_me1_design/tables/ figure_me3_peak_check.tsv and figure_me3_identity_normal.tsv
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md21_peak_provenance.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/proxy_tracks.R")
out <- "29_me1_design/tables"
d <- readRDS(file.path(out,"measured_peaks.rds"))
sources <- fread("29_polycomb/tables/support/plot_sources.tsv")[mark=="me3"]
historical <- c("normal_me3","P60_me3")
aliases <- c("alias_ctrl","alias_mut")
tracks <- c(age_tracks("P12"),age_tracks("adult"))

# 29md21.1  Compare the earlier normal references on their native scale ----
# Peak integral divided by width and maximum peak height
# capture different summaries of the same region.
checks <- list()
for (label in historical) {
  x <- d[source==label]
  for (track in c(aliases,tracks)) {
    measured <- x[[track]]
    checks[[length(checks)+1L]] <- data.table(source=label,sample=track,n=nrow(x),
          rho=cor(x$density,measured,method="spearman"),rho_height=cor(x$height,measured,method="spearman"))
  }
}
ranked <- rbindlist(checks)
print(ranked[order(-rho),head(.SD,3L),by=source])
write_precise(ranked,file.path(out,"figure_me3_identity_normal.tsv"))

# 29md21.2  Use each source's own measured intervals ----
# The log correlation applies a 0.001 floor to the candidate.
# The rank comparison uses the observed mean without clipping.
scores <- list()
for (i in seq_len(nrow(sources))) {
  label <- basename(sources$path[i])
  x <- d[source==label]
  stopifnot(nrow(x)>0L,min(x$density)>0)
  for (gt in c("ctrl","mut")) for (sample in c(paste0("alias_",gt),track_key("adult","me3",gt))) {
    y <- x[[sample]]
    scores[[length(scores)+1L]] <- data.table(source=label,condition=sources$gt[i],
        sheet_rep=sources$sheet_rep[i],measured=sub("^alias_","reference_",sample),n=nrow(x),
        rho=cor(x$density,y,method="spearman"),r=cor(log2(x$density),log2(pmax(y,.001))))
  }
}
table <- rbindlist(scores)
print(table[startsWith(measured,"reference_")][order(-rho),head(.SD,2L),by=measured])
write_precise(table,file.path(out,"figure_me3_peak_check.tsv"))
cat("Saved",nrow(table),"comparisons over",nrow(sources),"peak files in",out,"\n")
