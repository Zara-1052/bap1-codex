# Rscript verification/external/check_79j.R
# Recreate the actual geometry without resaving any outputs. Source rows
# had 12 digits, allowing a 5e-11 difference in values below 12 and
# 5e-10 below 100. Match labels and symbol classes without rounding.
source("verification/core/compare.R")
source("shared/formats.R")
replay <- "verification/external/iterations/79"
plot_code <- parse(file="79_same_sites/section_79j_same_sites_figure.R")
ggsave <- function(...) invisible(NULL)
for (expr in plot_code) {
  if (is.call(expr) && as.character(expr[[1]])[1] %in% c("dir.create","write_precise")) next
  eval(expr)
}
keys <- c("mode","arm","label","item")
columns <- c("value","lo","hi",pairs)
actual <- read_tsv(file.path(figures,"figure_data.tsv"))
tests <- list(archive=compare_tables(actual,"../verification/figure_data.tsv","archive",keys,columns,6e-10))
for (v in c("first","final")) {
  path <- file.path(replay,v)
  target <- read_tsv(file.path(path,"figure_data.tsv"))
  tests[[v]] <- compare_tables(actual,target,v,keys,columns,6e-10)
  interval <- displayed <- list()
  for (k in c("mean","slope")) {
    plot <- measure_panel(k,v)
    built <- ggplot_build(plot)$data
    p <- points[points$panel==k & points$version==v, ]
    e <- estimates[estimates$panel==k & estimates$version==v, ]
    stopifnot(all(built[[4]]$shape==ifelse(p$sex=="M",21,22)),
      all(built[[4]]$colour==colour[p$arm]),all(built[[3]]$fill==colour[e$arm]),
      all(built[[5]]$label==sub("-","−",sprintf("%+.2f",e$value),fixed=TRUE)))
    displayed[[k]] <- data.frame(panel=k,x=c(built[[3]]$x,built[[4]]$x),
                                  y=c(built[[3]]$y,built[[4]]$y))
    interval[[k]] <- data.frame(panel=k,lo=built[[2]]$x,hi=built[[2]]$xend,y=built[[2]]$y)
  }
  tests[[paste(v,"points")]] <- compare_tables(bind_rows(displayed),
              read_parquet(file.path(path,"points.parquet")),paste(v,"points"),
              c("panel","y","x"),c("x","y"),6e-10)
  tests[[paste(v,"intervals")]] <- compare_tables(bind_rows(interval),
              read_parquet(file.path(path,"limits.parquet")),paste(v,"intervals"),
              c("panel","y"),c("lo","hi","y"),6e-10)
}
save_comparison(do.call(rbind,tests),"verification/external/79j.tsv")
