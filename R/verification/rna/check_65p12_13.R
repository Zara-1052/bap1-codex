# From research/R   Rscript verification/rna/check_65p12_13.R
source("verification/rna/meth_panel_checks.R")
checks <- arrays <- list()
p <- read5("peak_odds")
g <- read5("gene_odds")
for (which in c("peak","gene")) {
  name <- if(which=="peak") "p3_gst_peaks_polycomb_odds" else "p3_gst_genes_polycomb_section30_logic"
  x <- if(which=="peak") p else g
  key <- if(which=="peak") c("polycomb_definition","case","comparator") else c("polycomb_definition","outcome")
  checks[[which]] <- check5(name,x,key)
  checks[[paste(which,"p")]] <- compare_sheet(x[c(key,"p_fisher")],ref5(name)[c(key,"p_fisher")],
         paste(which,"tail"),key,atol=0,rtol=1e-8,signed="p_fisher",hits="p_fisher")
}
finish5(checks,"12_13")
replay <- read_npz(file.path(capture5,"panels.npz"))
v <- read_npz(file.path(capture5,"verification.npz"),c("Conc_dec","Conc_ctrl_dec","Conc_dec_all","Conc_ctrl_dec_all"))
peaks <- read_panel_file("peak_odds_inputs.rds")
genes <- read_panel_file("gene_odds_inputs.rds")$all
draws <- read_panel_file("gene_bootstrap.rds")$draws
arrays$decile <- part4("Concentration deciles",peaks$conc$id-1,replay$peak10)
arrays$gene <- part4("Joined symbol order",genes$genes,replay$gene_order)
arrays$bins <- part4("Assignment strata",genes$bins$id-1,replay$genes5)
for (field in c("Conc","Conc_ctrl")) for (which in c("all","comparison")) {
  name <- paste0(field,"_dec",if(which=="all") "_all" else "")
  arrays[[name]] <- part4(name,peaks$groups[[paste(field,which)]]-1,v[[name]])
}
for (j in seq_along(peaks$original$intervals)) {
  interval <- peaks$original$intervals[[j]]
  stopifnot(all(interval$kept))
  for (field in c("samples","cells","log")) {
    key <- paste0("or_",field,j+16)
    x <- switch(field,samples=draws$index-1L,cells=interval$counts,log=interval$log_or)
    arrays[[key]] <- part4(key,x,replay[[key]],tol=if(field=="log") 1e-12 else 0,sign_test=field=="log")
  }
}
arrays5(arrays,"12_13_inputs")
