# Rscript verification/external/check_70hi.R
# Exact labels, points, denominators and numerical categories.
# Allow 1e-12 relative in the reported 15-digit correlations and
# p-values and 1e-12 absolute on quantiles and plotted summaries.
source("verification/core/compare.R")
source("shared/precision.R")
suppressPackageStartupMessages(library(dplyr))
old <- "../investigations/tet_reference/historical"
lab <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream")
tables <- file.path(lab,"plots/visualizations/tables")
root <- "70_purkinje/tables"
data.table::setDTthreads(1L)
checks <- list()
labels <- read_tsv(file.path(root,"neuronal_labels.tsv"))
mapping <- read_tsv(file.path(root,"neuronal_mappings.tsv.gz"))
terms <- read_tsv(file.path(root,"neuronal_terms.tsv"))
syn <- mapping$go_id %in% terms$go_id[terms$synapse]
rosters <- c(narrow="61_neuronal_gene_set",broad="72_neuronal_gene_set_go_derived",
             synapse="76_synapse_axon_gene_set",coordinated="mecp2_coordinated_genes")
for (name in names(rosters)) {
  ids <- read_tsv(file.path(tables,paste0(rosters[name],".tsv")))$gene
  source <- switch(name,broad=unique(mapping$symbol),synapse=unique(mapping$symbol[syn]),
      labels$gene[labels[[name]]])
  checks[[name]] <- compare_tables(data.frame(gene=source),data.frame(gene=ids),name,"gene")
  stopifnot(all(labels[[name]]==(labels$gene %in% ids)))
}
legacy <- read_tsv(file.path(root,"downstream_correlations.tsv")) %>% filter(spec=="floor_all by_name")
for (id in c("61f","78d")) {
  original <- read_tsv(file.path(tables,paste0(substr(id,1,2),"_tetko_comparison.tsv")))
  checks[[id]] <- compare_tables(legacy[legacy$source==id,names(original)],original,
                      id,"group",c("rho","p_value"),rtol=1e-12)
}
source <- read.delim(file.path(old,"tet_ko_comparison_summary.tsv"),quote="")
bars <- read_tsv(file.path(root,"median_bars.tsv"))
values <- subset(bars,spec=="floor_all by_name")
stopifnot(all(values$plot_value==as.numeric(source$value[2:3])),all(values$displayed_ratio==as.numeric(source$value[4])))
db <- read_tsv(file.path(tables,"diffbind_gene_level_all_marks.tsv"))
tet <- read_tsv(file.path(old,"tet_ko_gene_signal.tsv"))
h <- merge(db[c("gene","delta_ratio")],tet[c("gene","delta_ratio_tet")],by="gene")
points <- read_tsv(file.path(root,"downstream_points.tsv.gz"))
actual <- subset(points,spec=="floor_all by_name",select=c(gene,delta_ratio_bap1,delta_ratio_tet))
names(actual) <- names(h)
checks$points <- compare_tables(actual,h,"scatter","gene",c("delta_ratio","delta_ratio_tet"),1e-13)
save_comparison(do.call(rbind,checks),"verification/external/70hi.tsv")

# Re-evaluate each transformation in the nine-panel diagnostics.
# Validate the 15 labels plus configured examples and the 37 summary
# metrics separately. The stored scatter trend uses a 95% pointwise band.
panel <- list()
directory <- "70_purkinje/historical/panels"
gene_labels <- c("Syt1","Zbtb20","Trpm3","Epha3","Mcu","Cntnap2","Lpp","Dlgap1","Arhgap26","Cdh8")
for (history in c("original","unfloored","common")) {
  z <- readRDS(file.path(directory,paste0(history,".rds")))
  d <- z$genes
  if (history=="original") {
    frozen <- read.delim(file.path(old,"tet_ko_comparison_matched_genes.tsv"))
    stopifnot(identical(d$gene,frozen$gene))
    for (k in grep("ratio|relative",names(d),value=TRUE)) stopifnot(max(abs(d[[k]]-frozen[[k]]))<1e-12)
  }
  n <- nrow(d)
  score <- abs(d$delta_ratio_bap1)+abs(d$delta_ratio_tet)
  target <- unique(c(d$gene[order(-score)[1:15]],d$gene[d$gene %in% gene_labels]))
  stopifnot(identical(z$labels$gene,target),all(abs(z$categories$pct-100*z$categories$n/n)<1e-13))
  for (type in c("control","delta","relative")) {
    fields <- switch(type,control=c("ratio_ctrl_bap1","ratio_wt_tet"),
                    delta=c("delta_ratio_bap1","delta_ratio_tet"),relative=c("relative_delta_bap1","relative_delta_tet"))
    input <- z$long[[type]]
    stopifnot(identical(input,c(d[[fields[1]]],d[[fields[2]]])))
    curve <- z$curves[[type]]
    for (side in 1:2) {
      v <- curve[curve$group==side, ]
      expected <- density(d[[fields[side]]],from=min(input),to=max(input),n=512L)
      stopifnot(nrow(v)==512L,max(abs(expected$x-v$x))<1e-12)
      maxdiff <- max(abs(expected$y-v$density))
      panel[[paste(history,type,side)]] <- data.frame(history,type,side,n,points=nrow(v),maxdiff)
    }
  }
  for (name in c("absolute","relative")) {
    qq <- z[[name]]
    fields <- if (name=="absolute") c("delta_ratio_bap1","delta_ratio_tet") else
                                    c("relative_delta_bap1","relative_delta_tet")
    for (i in 1:2) {
      ref <- quantile(d[[fields[i]]],seq(0,1,length.out=5000),names=FALSE)
      stopifnot(max(abs(ref-qq[[i+1L]]))<1e-12)
    }
    fit <- sum(qq$bap1_q*qq$tet_q)/sum(qq$tet_q^2)
    stopifnot(abs(fit-z$summary[if (name=="absolute") "qq_slope" else "relative_qq_slope"])<1e-12)
  }
  trend <- z$curves$scatter
  predict <- stats::predict(lm(delta_ratio_tet~delta_ratio_bap1,data=d),
          newdata=data.frame(delta_ratio_bap1=trend$x),interval="confidence")
  stopifnot(max(abs(predict-as.matrix(trend[c("y","ymin","ymax")])))<1e-12)
  box <- z$curves$boxplots
  for (j in seq_len(nrow(box))) {
    k <- as.integer(box$PANEL[j])
    column <- if (box$x[j]==1) "delta_ratio_bap1" else "delta_ratio_tet"
    y <- d[[column]][d$chromatin_state==sort(unique(d$chromatin_state))[k]]
    quartiles <- quantile(y,c(.25,.5,.75),names=FALSE)
    stopifnot(all(quartiles==as.numeric(box[j,c("lower","middle","upper")])))
  }
  stopifnot(nrow(z$effects)==8L,nrow(z$states)==7L,all(z$states$p_adj==p.adjust(z$states$wilcox_p,"BH")))
}
audit <- bind_rows(panel)
print(audit)
write_precise(audit,"verification/external/70d2_curves.tsv")
stopifnot(max(audit$maxdiff)<1e-12)
