# Rscript verification/external/check_58h.R
# The original plot consumed 12 significant digits. Its largest absolute
# rounding increment here is below 5e-11. Require exact labels, symbols,
# counts and pairing. Check the actual layer coordinates to 1e-10.
source("verification/core/compare.R")
source("shared/formats.R")
replay <- "verification/external/iterations/58/figure"
old <- "../investigations/evoc_strands/results"
script <- parse(file="58_evoc/section_58h_strand_figure.R")
for (line in script) {
  if (is.call(line) && as.character(line[[1]])[1] %in% c("ggsave","write_precise","dir.create")) next
  eval(line)
}
coordinates <- label_text <- list()
panels <- list(A=A,B=B,C=C,D=D,E=E)
for (name in names(panels)) {
  g <- ggplot_build(panels[[name]])$data
  p <- g[[length(g)-1L]]
  l <- g[[length(g)]]
  shown <- filter(dots,panel==name)
  palette <- if (name=="D") strand_colours else mutant_colours
  stopifnot(all(p$shape==ifelse(shown$sex=="M",21,22)),all(p$fill==palette[shown$series]))
  coordinates[[name]] <- data.frame(panel=name,x=p$x,y=p$y)
  label_text[[name]] <- data.frame(panel=name,x=l$x,y=l$y,label=l$label)
  actual <- filter(bars,panel==name)
  segment <- g[[length(g)-2L]]
  stopifnot(all(segment$y==actual$value),all(segment$yend==actual$value),
      all(segment$x==actual$center-1.45*actual$spread),all(segment$xend==actual$center+1.45*actual$spread))
  if (name=="D") stopifnot(all(g[[2]]$ymin==actual$pool_lo),all(g[[2]]$ymax==actual$pool_hi))
}
expected <- read_tsv(file.path(old,"figure_chemistry.tsv"))
keys <- c("group","rule","method","effect","chemical","side")
numeric <- setdiff(names(expected),c(keys,"min_n","max_n"))
tests <- list(
  values=compare_tables(values,expected,"plot values",keys,numeric,1e-10),
  points=compare_tables(bind_rows(coordinates),read_parquet(file.path(replay,"points.parquet")),
                "points",c("panel","x","y"),c("x","y"),1e-10),
  labels=compare_tables(bind_rows(label_text),read_parquet(file.path(replay,"labels.parquet")),
                "labels",c("panel","x","y"),c("x","y"),1e-10))
save_comparison(do.call(rbind,tests),"verification/external/58h.tsv")
