# From research/R   Rscript verification/rna/check_65p11.R
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/heatmap_colors.R")
m <- read_panel_file("heatmap.rds")
lab <- read4("63_cluster_assignments.tsv",lab_tables)
raw <- read4("63_peak_signal_matrix.tsv",lab_tables)
checks <- list()
checks$sample <- compare_sheet(m$peaks[names(lab)],lab,"Ward labels and selected positions")
checked <- data.frame(m$peaks[names(raw)[1:6]],m$control$matrix,check.names=FALSE)
checks$matrix <- compare_sheet(checked,raw,"Clipped control matrix",atol=1e-10,rtol=1e-10)
checks$shares <- check5("p3_section63_subsample_polycomb_share",read5("heatmap_shares"),"mecp2_class")
checks$groups <- check5("p3_section63_clusters_polycomb",read5("heatmap_clusters"),c("cluster","mecp2_class"))
scores <- as.matrix(raw[,7:16])
tree <- hclust(dist(scores),method="ward.D2")
checks$tree <- compare_sheet(data.frame(group=m$control$group),data.frame(group=paste("Cluster",cutree(tree,k=4))),
  "Recluster the retained matrix")
finish5(checks,"11")
folder <- file.path(dirname(lab_tables),"63_mecp2_master_heatmap")
svg <- function(id) readLines(file.path(folder,id,paste0(id,".svg")),warn=FALSE)
value <- function(x,key) as.numeric(sub(paste0(".*",key,"='([0-9.]+)'.*"),"\\1",x))
fill <- function(x) sub(".*fill: (#......);.*","\\1",x)
ink <- setNames(c("#E41A1C","#756BB1","#984EA3","#4DAF4A","#377EB8","#FF7F00","#999999"),state_order)
status <- c("MeCP2 Up"="#D73027","MeCP2 Down"="#4575B4")
panels <- list()
for (type in c("control","change")) {
  x <- m[[type]]
  id <- if (type=="control") "63a_multimark_heatmap" else "63d_log2fc_heatmap"
  cells <- grep("^<rect .*height='0.15'.*fill: #",svg(id),value=TRUE)
  stopifnot(length(cells)==60000L)
  palette <- heatmap_colors()
  legend <- fill(grep("^<rect .*height='1.50'.*fill: #",svg(id),value=TRUE))
  panels[[paste(type,"palette")]] <- part4(paste(type,"palette"),palette,legend)
  order <- x$tree$order
  mat <- x$matrix[order,]
  level <- cut(as.vector(mat),breaks=seq(min(mat),max(mat),length.out=101L),include.lowest=TRUE,labels=FALSE)
  panels[[type]] <- part4(paste(type,"ordered signal"),palette[level],fill(cells[1:50000]))
  panels[[paste(type,"GST")]] <- part4(paste(type,"GST annotation"),
      status[m$peaks$mecp2_class[order]],fill(cells[50001:55000]))
  panels[[paste(type,"labels")]] <- part4(paste(type,"state annotation"),
      ink[m$peaks$chromatin_state[order]],fill(cells[55001:60000]))
}
# The original facets were emitted down columns. Compare their heights
# and both ends of every error bar in page points.
profiles <- read5("heatmap_profiles")
profiles <- profiles[order(match(profiles$cluster,paste("Cluster",c(1,3,2,4))),
                            match(profiles$mark,colnames(scores))),]
old <- svg("63b_cluster_profiles")
bars <- grep("^<rect .*fill-opacity: 0.80",old,value=TRUE)
bounds <- grep("^<rect .*height='273.17'.*fill: #FFFFFF",old,value=TRUE)
ranges <- range(profiles$mean_z-profiles$se,profiles$mean_z+profiles$se)
transform_y <- function(z) rep(value(bounds,"y"),each=10)+
                           rep(value(bounds,"height"),each=10)*(.05+(ranges[2]-z)/diff(ranges))/1.1
heights <- abs(transform_y(profiles$mean_z)-transform_y(0))
segments <- grep("^<polyline .*stroke-width: 0.97; stroke-linecap: butt;",old,value=TRUE)
z <- do.call(rbind,lapply(segments,function(line) {
  as.numeric(strsplit(sub(".*points='([^']+)'.*","\\1",line),"[ ,]")[[1]])
}))
errors <- z[z[,1]==z[,3] & z[,2]!=z[,4],,drop=FALSE]
stopifnot(nrow(errors)==40L)
# A fixed limit in points. part4's numeric tolerance scales by 1+abs(x),
# so compare coordinate differences to zero.
panels$bars <- part4("Profile heights",heights-value(bars,"height"),rep(0,40),.02)
panels$upper <- part4("Upper error bars",transform_y(profiles$mean_z+profiles$se)-errors[,2],rep(0,40),.02)
panels$lower <- part4("Lower error bars",transform_y(profiles$mean_z-profiles$se)-errors[,4],rep(0,40),.02)
composition <- rbind(read5("heatmap_state_composition"),read5("heatmap_direction"))
old <- svg("63c_cluster_composition")
bars <- grep("^<rect .*width='67.74'",old,value=TRUE)
status_label <- names(c(ink,status))[match(fill(bars),c(ink,status))]
cluster <- paste("Cluster",((match(value(bars,"x"),unique(value(bars,"x")))-1L)%%4L)+1L)
which_row <- match(paste(cluster,status_label),paste(composition$cluster,composition$label))
stopifnot(!anyNA(which_row),!anyDuplicated(which_row),length(which_row)==nrow(composition))
scale <- value(grep("^<rect .*height='358.18'.*fill: #FFFFFF",old,value=TRUE)[1],"height")/1.1
panels$composition <- part4("Composition bar heights",scale*composition$frac[which_row]-value(bars,"height"),
                            numeric(nrow(composition)),.02)
arrays5(panels,"11_rendered")
