# From research/R   Rscript verification/rna/check_65gy07_09.R
source("verification/rna/gst_checks.R")
checks <- arrays <- list()
summary <- read_gst("lab_counts_run_term.tsv",young_tables)
checks$adult <- check_gst(old_young,"lab_counts_run_term.tsv",summary[1:4,],"model",TRUE,tol=1e-8)
keys <- read_gst("raw_aug.rds")$interval
measured <- read_gst("lab_fits/measured.rds",young_tables)
results <- read_results("aug")
idx <- match(measured$table$rid,peak_key(results))
stopifnot(!anyNA(idx),!anyDuplicated(idx),length(idx)==nrow(results),all(measured$keep))
arrays$p <- part4("August measured p",measured$table$pvalue,results$p.value[idx],1e-8,TRUE,cut=.05)
arrays$q <- part4("August measured q",measured$table$padj,results$FDR[idx],1e-8,TRUE,cut=.05)
arrays$direction <- part4("August measured call",ifelse(measured$table$padj<.05,sign(measured$table$lfc),0),
                            ifelse(results$FDR[idx]<.05,sign(results$Fold[idx]),0))
lab <- read_gst("fc_adult_calls.tsv",young_tables)
alt <- read_gst("fc_interactions.tsv",young_tables)
calls <- rbind(lab,alt)
checks$ends <- check_gst(old_young,"fc_deseq_calls.tsv",calls,"test",TRUE,tol=1e-8,hits="min_padj")
p13 <- read_gst("p13win_calls.tsv",young_tables)
checks$p13 <- check_gst(old_young,"p13win_calls.tsv",p13,c("libsize","design"),TRUE,tol=1e-8,hits="min_padj")
arrays$ends <- part4("featureCounts q minima",calls$min_padj,
                         ref_gst(old_young,"fc_deseq_calls.tsv",TRUE)$min_padj,1e-8,TRUE,cut=.05)
arrays$p13 <- part4("P13 q minima",p13$min_padj,
                         ref_gst(old_young,"p13win_calls.tsv",TRUE)$min_padj,1e-8,TRUE,cut=.05)
disp <- read_gst("fc_dispersion.tsv",young_tables)
arrays$spread <- part4("fc_deseq.log common dispersion",signif(disp$common_dispersion,7),
                          c(.05856526,.06250253,.05830701,.08077289))
arrays$rows <- part4("fc_deseq.log tested rows",disp$n_rows,c(32329,4669,36382,6402))
finish_gst(checks,"y07_09")
finish_arrays(arrays,"y07_09_details")
