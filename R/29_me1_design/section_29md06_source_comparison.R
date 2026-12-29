# 29_me1_design/section_29md06_source_comparison.R
# Which of the three archived H3K27me1 analyses generated the eight PCA symbols?
# Unit    one colored source marker in drawing order and one heatmap column
# Inputs  29md05 decoded PCA and S5 vector measurements, three 29c01 laboratory releases
# Outputs 29_me1_design/tables/ figure_pca agreement and transform, heatmap columns and concentration scale
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md06_source_comparison.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/page_geometry.R")
out <- page_root
paths <- report_sources()
t <- figure_objects()
all <- fread(file.path(out,"figure_pca_points.tsv"),dec=".")
p <- t[x0<220 & y0<175 & between(width,4.5,4.8) & between(height,4.5,4.8) & curves==4L]
stopifnot(nrow(p)==8L,identical(p$fill,rep(c("0,0,0","-"),each=4L)))
print(p[,.(j,fill,x,y)])

# 29md06.1  Align PCA points against each version using two independent axes ----
# Preserve the color order, with mutants first in the SVG.
# Sample order within a color is a drawing index. This step
# cannot establish biological replicate identity by itself.
agreement <- markers <- heatmaps <- list()
for (name in names(paths)) {
  a <- all[archive==name]
  stopifnot(nrow(a)==8L,uniqueN(a$color)==2L,identical(startsWith(a$color,"rgb(18."),rep(c(TRUE,FALSE),each=4L)))
  horizontal <- axis_fit(-a$x,p$x)
  vertical <- axis_fit(a$y,p$y)
  dx <- horizontal$value-p$x
  dy <- vertical$value-p$y
  residual <- sqrt(dx^2+dy^2)
  markers[[name]] <- data.table(source=name,condition=rep(c("mut","ctrl"),each=4L),
       order_in_group=rep(1:4,2L),archive_x=a$x,archive_y=a$y,paper_x=p$x,paper_y=p$y,dx,dy)

  # 29md06.2  Confirm the independent heatmap row count per column ----
  calls <- fread(paths[[name]],sep="\t")
  selected <- sum(calls$FDR<=.05)
  heat <- fread(file.path(out,paste0("figure_heatmap_",name,".tsv.gz")),dec=".")
  counts <- heat[between(width,33,35) & height<1,.(rows=.N),by=x0]
  stopifnot(nrow(counts)==8L,all(counts$rows==selected))
  heatmaps[[name]] <- cbind(archive=name,counts)
  agreement[[name]] <- data.table(label=name,FDR05=selected,rows_in_heatmap=min(counts$rows),
       reported=nrow(calls),mitochondrial=sum(calls$seqnames=="chrM"),heatmap_libraries=nrow(counts),
       x0=horizontal$offset,xscale= -horizontal$slope,y0=vertical$offset,yscale=vertical$slope,
       rms=sqrt(mean(residual^2)),max_error=max(residual))
}
print(rbindlist(agreement))
write_precise(rbindlist(agreement),file.path(out,"figure_pca_agreement.tsv"))
write_precise(rbindlist(markers),file.path(out,"figure_pca_transform.tsv"))
write_precise(rbindlist(heatmaps),file.path(out,"heatmap_columns.tsv"))

# 29md06.3  Derive the concentration units from the stored group means ----
# Restrict to positive values of both recorded concentrations.
# Equal group sizes make the arithmetic mean of the two
# back-transformed group concentrations the overall level.
v2 <- as.data.table(tsv_decimal(paths[["v2"]]))
chosen <- v2[Conc_ctrl>0 & Conc_mut>0]
scales <- lapply(c(2,10),function(base) {
  fitted <- log((base^chosen$Conc_ctrl+base^chosen$Conc_mut)/2)/log(base)
  gap <- abs(fitted-chosen$Conc)
  data.table(base,n=nrow(chosen),within_1e_minus8=sum(gap<1e-8),max_abs=max(gap),median=median(gap),
           rms=sqrt(mean(gap^2)))
})
print(rbindlist(scales))
write_precise(rbindlist(scales),file.path(out,"figure_concentration_scale.tsv"))
cat("Saved both axis registrations and concentration diagnostics in",out,"\n")
