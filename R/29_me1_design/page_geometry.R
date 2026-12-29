# 29_me1_design/page_geometry.R
# Compare the source positions with vector symbols after allowing
# one origin and slope per axis. Keep the observed order separate
# from the sorted marginals used to calibrate the axes.
source("shared/measurements.R")
source("shared/precision.R")
source("shared/decimal_input.R")
page_root <- "29_me1_design/tables"
magenta <- "236,0,140"
purple <- "46,0,139"
figure_objects <- function() {
  x <- fread(file.path(page_root,"figure_s5_vectors.tsv.gz"),dec=".")
  # A published shortest-decimal handoff precedes matching.
  # Preserve it before resolving multiple symbols in one pixel.
  fields <- c("x0","x1","y0","y1","width","height")
  converted <- reparse_decimal(x[,..fields])
  x[,(fields):=as.data.table(converted)]
  x[,x:=(x0+x1)/2]
  x[,y:=(y0+y1)/2]
  x
}
axis_fit <- function(x,y) {
  stopifnot(length(x)==length(y),length(x)>2L,all(is.finite(x+y)))
  X <- cbind(1,sort(x))
  # Keep the LAPACK least-squares path for very close points.
  # Check the same coefficients against a direct R QR fit.
  np <- reticulate::import("numpy",convert=FALSE)
  raw <- np$linalg$lstsq(X,sort(y),rcond=NULL)
  coefficients <- as.numeric(reticulate::py_to_r(raw[[0L]]))
  stopifnot(max(abs(coefficients-lm.fit(X,sort(y))$coefficients))<1e-9)
  fitted <- coefficients[1L]+coefficients[2L]*x
  list(offset=coefficients[1L],slope=coefficients[2L],value=fitted,error=max(abs(sort(fitted)-sort(y))))
}
report_sources <- function() {
  x <- fread("29_coding/tables/h3k27me1_sources.tsv")
  codes <- c("initial","v2","v3")
  ids <- match(paste0("dpa_",codes),x$label)
  setNames(x$path[ids],codes)
}
