# From research/R   Rscript verification/rna/check_65gs09.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
source("shared/measurements.R")
root <- file.path(gst_replay,"grids")
checks <- arrays <- list()
checks$group <- check_gst(old_scale,"percentile_set_test.tsv",read_scale("percentile_set_test.tsv"),
                           c("grouping","group"))
checks$nf <- check_gst(old_scale,"v_bigwig_nf.tsv",read_scale("bigwig_nf.tsv"),"track",TRUE)
checks$offset <- check_gst(old_scale,"v_bigwig_offsets.tsv",read_scale("bigwig_offsets.tsv"),"batch",TRUE)
checks$mask <- check_gst(old_scale,"p99_upmask.tsv",read_scale("p99_upmask.tsv"),c("variant","batch"))
checks$track <- check_gst(old_scale,"p99_upmask_tracks.tsv",read_scale("p99_upmask_tracks.tsv"),c("variant","track"))
checks$p99 <- check_gst(old_scale,"v_p99.tsv",read_scale("p99_checks.tsv"),c("set","track"),TRUE)
masks <- subset(read_scale("p99_by_mask.tsv"),variant!="half_open_manual")
checks$each <- check_gst(old_scale,"v_p99_upmask_tracks.tsv",masks,c("variant","track"),TRUE)
offset <- subset(read_scale("p99_alternatives.tsv"),variant!="half_open_manual")
first <- subset(offset,!endsWith(variant,"_withX"))
checks$earlier <- check_gst(old_scale,"v_p99_upmask_run1.tsv",first,c("variant","batch"),TRUE)
reference <- ref_gst(old_scale,"v_p99_upmask.tsv",TRUE)
# Pandas printed these NumPy float32 values with the shortest decimal
# that round-trips back to the same 32-bit representation.
reference$imposed_offset_geometric <- float32(reference$imposed_offset_geometric)
checks$both <- compare_sheet(offset[names(reference)],reference,"v_p99_upmask.tsv",c("variant","batch"),
                              exact="imposed_offset_geometric")
log <- readLines(file.path(old_scale,"verify/logs/v_bigwig.log"))
d <- read.table(text=grep(" aut_total ",log,value=TRUE))
total <- read_scale("native_totals.tsv")
names <- sub("^pooled_MeCP2Mut$","pooled_mut",sub("^pooled_MeCP2Ctrl$","pooled_ctrl",total$name))
arrays$totals <- part4("native totals",total$whole_total,d$V3[match(names,d$V1)],1e-12)
metrics <- read_scale("native_gene_means.rds")
restored <- read4("native_extended.tsv.gz",root)
stopifnot(identical(restored$gene,rownames(metrics$native)))
for (name in colnames(metrics$native)) {
  old <- read4(paste0(name,".tsv.gz"),root)
  stopifnot(identical(old$gene,rownames(metrics$native)))
  arrays[[name]] <- part4(name,metrics$native[,name],old$first,1e-12)
  arrays[[paste0(name,"_final")]] <- part4(paste(name,"restored"),metrics$native_restored[,name],restored[[name]],1e-12)
}
snap <- file.path(gst_replay,"..","first_native")
for (file in list.files(snap,pattern="[.]rds$")) {
  current <- file.path(scale_tables,"native",file)
  arrays[[paste0("replicate",file)]] <- part4(paste("before pooled correction",file),
                          unname(tools::md5sum(current)),unname(tools::md5sum(file.path(snap,file))))
}
finish_gst(checks,"s09")
finish_arrays(arrays,"s09_native")
