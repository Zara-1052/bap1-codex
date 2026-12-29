# From research/R   Rscript verification/rna/check_65gy21.R
source("verification/rna/gst_checks.R")
d <- read_gst("library_points.tsv",young_tables)
interval <- read_gst("library_intervals.tsv",young_tables)
peaks <- ref_gst(old_young,"regions_adult.tsv.gz")
snap <- ref_gst(old_young,"library_table.tsv")
lib <- snap[match(d$track,snap$track),]
x <- read_gst("fragments/adult_q15.rds")
target <- peaks$FDR<.05 & peaks$Fold>0
share <- log2(colSums(x[target,d$track])/lib$aut_frag_q15)
ref <- subset(ref_gst(old_young,"effects_aggregate.tsv"),site_set=="lab_up"&scale=="lib"& !startsWith(run,"ratio_"))
idx <- match(interval$run,ref$run)
stopifnot(!anyNA(idx),nrow(d)==30L,all(d$genotype==lib$genotype),
    all(d$group==ifelse(lib$stage=="adult",paste0("a",lib$batch),lib$stage)))
arrays <- list(points=part4("selected log shares",d$log2_share,as.numeric(share),1e-12),
 membership=part4("effect counts",interval$n_sites,ref$n_sites[idx]),
 intervals=part4("effect, lower, upper",as.matrix(interval[c("effect","rep_lo","rep_hi")]),
     as.matrix(ref[idx,c("effect","rep_lo","rep_hi")]),1e-10,sign_test=TRUE),
 missing=part4("replicate interval availability",interval$available,!is.na(ref$rep_lo[idx])))
finish_arrays(arrays,"y21")
