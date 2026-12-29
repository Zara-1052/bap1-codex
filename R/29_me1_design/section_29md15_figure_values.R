# 29_me1_design/section_29md15_figure_values.R
# Can the same eight samples show separation by collection or genotype depending on interval selection?
# Unit    one PCA display point, one P63–P78 expression-independent coding gene or one design total
# Inputs  29md02 effects and counts, 29md09–11 scores, independent projection and shared model subsets
# Outputs 29_me1_design/tables/ PCA locations and annotations, cohort cells, individual gene scatter and call counts
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md15_figure_values.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/library_panel.R")
out <- me1_root
scores <- fread(file.path(out,"me1_pca_samples.tsv"),dec=".")
fractions <- fread(file.path(out,"me1_pca_summary.tsv"),dec=".")
independent <- fread(file.path(out,"me1_projection_R.tsv"),dec=".")
changes <- me1_models("coding")
comparisons <- fread(file.path(out,"me1_coding_agreement.tsv"),dec=".")
models <- fread(file.path(out,"me1_coding_designs.tsv"),dec=".")
genes <- me1_input("coding")$d

# 29md15.1  Check the display against an independent prcomp fit ----
filter_pca <- function(x) x[scope=="ref_raw" & normalization=="depth" & transform=="log2" &
                            selection %in% c("all","archive")]
coordinates <- filter_pca(scores)
axes <- filter_pca(fractions)
for (version in c("all","archive")) {
  name <- if (version=="all") "all" else "significant"
  previous <- independent[mark=="map30" & normalization=="depth" & scope==name][order(pc)]
  selected <- axes[selection==version]
  stopifnot(max(abs(previous$fraction-c(selected$pc1,selected$pc2)))<1e-8)
}
coordinates[,c("dx","dy"):=list(6,3)]
coordinates[selection=="archive" & condition=="mut" & rep==3L,dy:=7]
coordinates[selection=="archive" & condition=="mut" & rep==4L,dy:= -12]
coordinates[selection=="archive" & condition=="ctrl" & rep==3L,c("dx","dy"):=list(-12,-5)]
coordinates[selection=="archive" & condition=="ctrl" & rep==4L,dy:=2]
write_precise(coordinates,file.path(out,"pca_plot_points.tsv"))
write_precise(axes,file.path(out,"pca_plot_axes.tsv"))

# 29md15.2  Retain only genes measured independently on both dates ----
first <- changes[model=="coding_depth_P63",.(id,logFC_P63=logFC,q_P63=q)]
second <- changes[model=="coding_depth_P78",.(id,logFC_P78=logFC,q_P78=q)]
both <- merge(first,second,by="id",sort=FALSE)
lost <- rbind(first[!second,on="id",.(id,only="P63")],second[!first,on="id",.(id,only="P78")])
write_precise(lost,file.path(out,"one_date_only.tsv"))
d <- cbind(both,genes[match(both$id,id),.(name,chrom,gene_bp)])
x <- d$logFC_P63
y <- d$logFC_P78
called <- d$q_P63<.05 & d$q_P78<.05
expected <- comparisons[first=="depth_P63" & second=="depth_P78"]
stopifnot(nrow(d)==expected$n_both,abs(cor(x,y)-expected$pearson)<1e-8,
          sum(called)==expected$both_selected,sum(called & x*y>0)==expected$same_both)
print(expected[,.(n_both,pearson,both_selected,same_both)])
write_precise(d,file.path(out,"me1_figure_collections.tsv.gz"))
write_precise(expected,file.path(out,"collection_labels.tsv"))

# 29md15.3  Recover the two staggered grids of the original hexagons ----
# The horizontal padding avoids endpoint roundoff. Choose the
# closer center in the scaled coordinate system. Preserve all
# membership IDs and raw frequencies before the log color scale.
nx <- 70L
ny <- as.integer(nx/sqrt(3))
padding <- 1e-9*diff(range(x))
x0 <- min(x)-padding
y0 <- min(y)
sx <- (diff(range(x))+2*padding)/nx
sy <- diff(range(y))/ny
u <- (x-x0)/sx
v <- (y-y0)/sy
dist1 <- (u-round(u))^2+3*(v-round(v))^2
dist2 <- (u-floor(u)-.5)^2+3*(v-floor(v)-.5)^2
regular <- dist1<dist2
ix <- ifelse(regular,round(u),floor(u)+.5)
iy <- ifelse(regular,round(v),floor(v)+.5)
bin <- ifelse(regular,round(u)*(ny+1L)+round(v),
              (nx+1L)*(ny+1L)+floor(u)*ny+floor(v))
cells <- data.table(id=d$id,bin,x=x0+sx*ix,y=y0+sy*iy)
density <- cells[,.(x=x[1L],y=y[1L],count=.N),by=bin][order(bin)]
polygon <- data.table(vertex=1:6,horizontal=c(.5,.5,0,-.5,-.5,0)*sx,
                         vertical=c(-.5,.5,1,.5,-.5,-1)*sy/3)
vertices <- density[rep(seq_len(nrow(density)),each=6L)]
vertices[,x:=x+polygon$horizontal]
vertices[,y:=y+polygon$vertical]
vertices[,vertex:=rep(polygon$vertex,times=nrow(density))]
stopifnot(sum(density$count)==nrow(d))
write_precise(cells,file.path(out,"gene_cells.tsv.gz"))
write_precise(density,file.path(out,"hex_counts.tsv"))
write_precise(vertices,file.path(out,"hex_vertices.tsv.gz"))

# 29md15.4  Count supported increases and decreases in four designs ----
models_to_plot <- c("coding_depth_group","coding_depth_collection","coding_depth_main","coding_TMM_main")
rows <- match(models_to_plot,models$model)
display <- models[rows]
stopifnot(all(display$n==17936L & display$kept==17834L),all(display$gain+display$loss==display$n_sig))
display[,position:=3:0]
write_precise(display,file.path(out,"model_bars.tsv"))
cat("Saved",nrow(density),"occupied hexagons and four design summaries in",out,"\n")
