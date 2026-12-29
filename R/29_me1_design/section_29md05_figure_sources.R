# 29_me1_design/section_29md05_figure_sources.R
# Which source geometry can identify the interval table used in Figure S5?
# Unit    a decoded SVG path, PDF vector or page label
# Inputs  29c01 laboratory source paths, Illustrator-compatible PDF and neighboring SVG files
# Outputs 29_me1_design/tables/ figure_s5 files, labels, vectors, line segments, PCA and heatmap shapes
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md05_figure_sources.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
source("shared/formats.R")
out <- "29_me1_design/tables"
sources <- fread("29_coding/tables/h3k27me1_sources.tsv")
versions <- c("initial","v2","v3")
figure <- sources[label=="figS5",path]
lab <- dirname(sources[label=="script_candidate",path])
files <- c(figure,file.path(lab,c("diffbind_peaklist_summits_false.R","ap_ml_diffbind_peaklist_summits_false.R")))
stopifnot(length(figure)==1L)

# 29md05.1  Read vector positions independently of the reported calls ----
# A PCA point is a filled cubic path 13.5 source units wide and
# high. Keep every filled heatmap path with a complete set of
# vertex coordinates. Cell dimensions are checked later.
svg_paths <- function(file) {
  document <- xml2::read_xml(file,options=c("NONET","HUGE"))
  paths <- xml2::xml_find_all(document,".//*[local-name()='path']")
  x <- data.table(fill=xml2::xml_attr(paths,"fill"),rule=xml2::xml_attr(paths,"fill-rule"),
          stroke=xml2::xml_attr(paths,"stroke-width"),d=xml2::xml_attr(paths,"d"))
  x[rule=="nonzero"]
}
range_box <- function(path) {
  hits <- gregexpr("[+-]?[0-9]+(?:[.][0-9]+)?",path,perl=TRUE)
  v <- as.numeric(regmatches(path,hits)[[1L]])
  if (length(v)<8L || length(v)%%2L!=0L) return(rep(NA_real_,4L))
  x <- matrix(v,ncol=2L,byrow=TRUE)
  c(min(x[,1L]),min(x[,2L]),max(x[,1L]),max(x[,2L]))
}
extract_bounds <- function(paths) {
  coords <- t(vapply(paths$d,range_box,numeric(4L)))
  colnames(coords) <- c("x0","y0","x1","y1")
  z <- cbind(paths[,.(color=fill)],as.data.table(coords))
  z[,width:=x1-x0]
  z[,height:=y1-y0]
  z[is.finite(x0)]
}
circles <- list()
for (version in versions) {
  report <- sources[label==paste0("dpa_",version),path]
  prefix <- file.path(dirname(report),basename(dirname(report)))
  pca <- paste0(prefix,"_PCA_plot.svg")
  heatmap <- paste0(prefix,"_heatmapcondition_plot.svg")
  files <- c(files,pca,heatmap,report)
  paths <- svg_paths(pca)[is.na(stroke) & grepl(" C ",d,fixed=TRUE)]
  bounds <- extract_bounds(paths)
  points <- bounds[abs(width-13.5)<=.05 & abs(height-13.5)<=.05,
                   .(archive=version,color,x=(x0+x1)/2,y=(y0+y1)/2,width,height)]
  stopifnot(nrow(points)==8L)
  circles[[version]] <- points
  cells <- extract_bounds(svg_paths(heatmap))[,!"color"]
  cells[,c("width","height"):=list(round(width,1L),round(height,1L))]
  cells[,archive:=version]
  print(cells[,.N,by=.(width,height)][order(-N)][1:6])
  write_precise(cells,file.path(out,paste0("figure_heatmap_",version,".tsv.gz")))
}
write_precise(rbindlist(circles),file.path(out,"figure_pca_points.tsv"))
write_precise(data.table(path=files,bytes=file.size(files),sha256=fingerprint(files)),
             file.path(out,"figure_s5_files.tsv"))

# 29md05.2  Identify the drawing primitives and color channels ----
# The PDF decoder supplies raw page coordinates, colors and
# path elements. Classify them in R. Keep zero-based object
# indices so an inferred summit can be followed back to its path.
decoder <- reticulate::import_from_path("read_vector_pdf",path="29_me1_design")
page <- decoder$decode(figure)
parts <- as.data.table(page$parts)
words <- as.data.table(page$labels)
shapes <- as.data.table(page$geometry)
rgb_code <- function(red,green,blue) {
  text <- paste(round(red*255),round(green*255),round(blue*255),sep=",")
  ifelse(is.na(red),"-",text)
}
objects <- shapes[,.(j,sequence,kind,edge=rgb_code(edge_r,edge_g,edge_b),
                 fill=rgb_code(fill_r,fill_g,fill_b),x0,y0,x1,y1,width=x1-x0,height=y1-y0)]
numbers <- parts[,.(parts=.N,curves=sum(type=="c"),lines=sum(type=="l"),rectangles=sum(type=="re")),by=j]
objects <- merge(objects,numbers,by="j",all.x=TRUE)
stopifnot(identical(as.integer(objects$j),seq_len(nrow(objects))-1L),!anyNA(objects$parts))
print(objects[,.N,by=.(kind,edge,fill)][order(-N)][1:8])
write_precise(words,file.path(out,"figure_s5_labels.tsv"))
write_precise(objects,file.path(out,"figure_s5_vectors.tsv.gz"))
saveRDS(parts[type=="l"],file.path(out,"figure_line_segments.rds"))
cat("Saved",nrow(objects),"objects and",nrow(words),"word boxes in",out,"\n")
