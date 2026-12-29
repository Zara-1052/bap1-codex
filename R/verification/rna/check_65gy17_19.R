# From research/R in mariner_env   Rscript verification/rna/check_65gy17_19.R
source("verification/rna/gst_checks.R")
young <- function(name) read_gst(name,young_tables)
tables <- arrays <- list()
mask <- young("mask_totals.tsv")
spans <- young("alignment_mask_summary.tsv")
rows <- match(c("P13_ctrl1","a250917_ctrl1"),spans$lib)
arrays$mask <- part4("alignment and peak mask lengths",
 as.numeric(t(mask[c("bp","nonN","N")])),c(2462745373,1348436804,1114308569,59604405,56376703,3227702,
                                           10525921,9690253,835668))
arrays$alignments <- part4("sampled overlaps and mostly-N read spans",
 as.numeric(t(spans[rows,c("read1","mostly_n")])),c(319559,0,227429,0))
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(20261219L)
sizes <- read.delim("04_reference/tables/sequence.tsv")
starts <- unlist(lapply(1:2,function(i) unlist(lapply(autosomes,function(ch) {
  bound <- sizes$length[match(ch,sizes$chrom)]
  array_from_file(rng$integers(5000000L,as.integer(bound-5000000L),20L))
}))))
arrays$positions <- part4("recreated starts",young("alignment_queries.tsv")$start0,starts)
# FeatureCounts summary gives one successful assignment per pair
# even when several different peak annotations were hit.
counts <- young("union_fragments.tsv")
summary <- data.table::fread(file.path(young_tables,"aligned_union.tsv.summary"),data.table=FALSE,check.names=FALSE)
paths <- read_gst("featurecounts_order.tsv",young_tables)
stopifnot(identical(names(summary)[-1],paths$bam),identical(paths$lib,counts$lib))
arrays$distinct <- part4("all assigned templates vs union by chromosome",
             counts$all_templates,as.numeric(summary[summary$Status=="Assigned",-1]))
original <- young("fc_counts.rds")
arrays$all <- part4("original assignment sums",counts$all_assignments,colSums(original$adult))
arrays$gain <- part4("original gain sums",counts$gain_assignments,
                     colSums(original$adult[original$regions$FDR<.05 & original$regions$Fold>0,]))
tables$enrichment <- check_gst(old_young,"enrichment.tsv",young("enrichment.tsv"),c("site_set","track"))
tables$bounds <- check_gst(old_young,"background_bound.tsv",young("background_bound.tsv"),
                           c("site_set","run","which"),tol=1e-10)
tables$verified <- check_gst(old_young,"bound_check.tsv",young("bound_check.tsv"),
                            c("background","run","which"),TRUE,tol=1e-10)
d <- young("background_consequences.tsv")
print(aggregate(abs(change)~target+which,d,max))
calls <- young("young_pooled_calls.tsv")
tables$selected <- check_gst(old_young,"young_pooled_calls.tsv",calls,c("chrom","a","b"),tol=1e-8,
         signs=grep("^lfc",names(calls),value=TRUE),hits=c("padj","padj_adult14"))
for (field in c("padj","padj_adult14")) {
  ref <- ref_gst(old_young,"young_pooled_calls.tsv")
  ids <- function(x) paste(x$chrom,x$a,x$b)
  idx <- match(ids(ref),ids(calls))
  arrays[[field]] <- part4(field,calls[[field]][idx],ref[[field]],1e-8,TRUE,cut=.05)
}
for (id in c("overlap","background")) {
  file <- paste0("young_pooled_",id,".tsv")
  d <- young(file)
  tables[[id]] <- check_gst(old_young,file,d,tol=1e-10)
  arrays[[id]] <- part4(id,d$fisher_p,ref_gst(old_young,file)$fisher_p,1e-8,TRUE,cut=.05)
}
x <- young("union_membership.rds")
arrays$base <- part4("published count ranks",c(median(x$baseMean[x$call]),median(x$baseMean),
        median(rank(x$baseMean)[x$call]/nrow(x))),c(28.214958455213498,8.12044778359642,.9379635277538229),1e-12)
finish_arrays(arrays,"y17_19_details")
finish_gst(tables,"y17_19")
