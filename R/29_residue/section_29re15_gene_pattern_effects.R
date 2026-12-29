# 29_residue/section_29re15_gene_pattern_effects.R
# Are RNA, H3K27me3 and H3K27ac differences consistent across repeated gene nominations?
# Unit    a pooled weighted comparison in the 760 expressed genes or 701 with full positional data
# Inputs  29re14 pooled arm weights, 29re07 expression and 29re08 measured profiles
# Outputs 29_residue/tables/ residue_rotation RNA, marker and event summaries and per-library observations
# From research/R in mariner_env run
# Rscript 29_residue/section_29re15_gene_pattern_effects.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_rotations.R")
out <- residue_root
d <- selected_gene("initial")
rna <- readRDS(file.path(out,"rna_observations.rds"))
assay <- readRDS(file.path(out,"gene_profiles.rds"))
weights <- fread(file.path(out,"residue_rotation_weights.tsv.gz"))
events <- c("adult_genotype_up","adult_genotype_down","adult_genotype_negative","genotype_age_interaction_down")
marker_names <- c("early","adult","ac","me1")
stopifnot(identical(d$landmark,rna$landmark))

# 29re15.1  Inspect RNA before assessing marker positions ----
# The rest comparison pools 144 overlapping assignments. The
# three comparisons with two confirmed marks each use the
# initial assignment here. Both estimators fit actual libraries.
primary <- weights[population=="all" & method=="matched" & reference=="rest"]
stopifnot(identical(primary$landmark,d$landmark))
print(head(primary[order(-higher),.(landmark,id10,higher,comparison)]))
observed <- as.vector(crossprod(primary$higher-primary$comparison,rna$raw))
use <- rna_reserved(rna$meta)
print(age_by_library(rna$meta[use],observed[use]))

# 29re15.2  Estimate the three gene-level responses with matched chromosome draws ----
expression <- markers <- risks <- list()
for (scope in c("all","located")) {
  keep <- if (scope=="all") rep(TRUE,nrow(d)) else d$at_701
  x <- d[keep]
  draws <- chromosome_draws(x$chrom)
  assignments <- split(weights[population==scope],by=rotation_keys)
  for (id in names(assignments)) {
    z <- assignments[[id]]
    stamp <- z[1L,..rotation_keys]
    stopifnot(identical(z$landmark,x$landmark),identical(z$id10,x$id10))
    w <- as.matrix(z[,.(higher,comparison)])
    expression[[id]] <- gene_rna(x,rna$meta,rna$raw[keep,],rna$prior[keep,],w,draws,stamp)
    for (endpoint in events) {
      event <- weighted_event(x,w,x[[endpoint]],cbind(stamp,event=endpoint),draws)
      risks[[length(risks)+1L]] <- event$results
    }
    if (scope=="located") {
      stopifnot(identical(assay$ensembl,x$ensembl))
      markers[[id]] <- gene_marker_contrasts(x,assay$profiles[marker_names],w,draws,stamp)
    }
  }
}
prefix <- file.path(out,"residue_rotation_")
effects <- rbindlist(lapply(expression,"[[","effects"))
print(effects[population=="all" & reference=="rest" & library_set=="held" & arm=="difference",
              .(method,age,estimate,low,high,chr_low,chr_high)])
write_precise(effects,paste0(prefix,"rna.tsv"))
write_precise(rbindlist(lapply(expression,"[[","individual")),paste0(prefix,"rna_samples.tsv.gz"))
write_precise(rbindlist(lapply(markers,"[[","estimates")),paste0(prefix,"markers.tsv"))
write_precise(rbindlist(lapply(markers,"[[","library")),paste0(prefix,"marker_samples.tsv.gz"))
write_precise(rbindlist(risks),paste0(prefix,"events.tsv"))
cat("Saved",length(expression),"RNA and",length(markers),"position comparisons in",out,"\n")
