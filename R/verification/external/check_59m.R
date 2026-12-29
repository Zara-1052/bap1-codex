# Rscript verification/external/check_59m.R
# Verify the actual ggplot layers against both historical layouts.
# The original plot read 11 significant digits. For weighted percentages
# the worst absolute rounding is 5e-10. Allow 6e-10 on the entire display
# including signed effects. Identifiers, labels and group counts are exact.
source("verification/core/compare.R")
source("shared/formats.R")
script <- parse(file="59_masking/section_59m_matched_figure.R")
for (line in script) {
  if (is.call(line) && as.character(line[[1]])[1] %in% c("ggsave","write_precise","dir.create")) next
  eval(line)
}
# A shape and colour identify each input library. D distinguishes the
# sexes, whereas its horizontal bars use all four pairs.
built <- lapply(list(A=A,B=B,C=C,D=D,E=E),function(fig) ggplot_build(fig)$data)
stopifnot(all(built$A[[1]]$shape==ifelse(lib$gt=="control",16,15)),
          all(built$D[[2]]$shape==ifelse(pools$sex=="F",15,16)),
          all(built$D[[2]]$colour==colours[pools$arm]),
          all(built$D[[4]]$label==sprintf("%+.2f",labels$average)),
          all(built$E[[4]]$label==sprintf("%.2f",forest$effect)),
          identical(range_label("KR"),"568–592"),identical(range_label("Ac"),"1,540–1,665"))
mark <- function(panel,d) data.frame(panel,kind="point",x=d$x,y=d$y)
ends <- function(panel,d) data.frame(panel,kind="segment",x=c(d$x,d$xend),y=c(d$y,d$yend))
curve <- function(panel,d) {
  group <- names(colours)[match(d$colour,colours)]
  stopifnot(all(d$linetype==ifelse(group=="KR",1,2)))
  data.frame(panel,kind=group,x=d$x,y=d$y)
}
layers <- rbind(mark("A",built$A[[1]]),ends("A",built$A[[2]]),
                curve("B",built$B[[2]]),curve("C",built$C[[2]]),
                mark("D",built$D[[2]]),ends("D",built$D[[3]]),
                mark("E",built$E[[3]]),ends("E",built$E[[2]]))
tests <- list()
reference <- "../investigations/masking/results"
for (version in c("initial","final")) {
  ref <- read_parquet(file.path("verification/external/iterations/59/figure",version,"layers.parquet"))
  tests[[version]] <- compare_tables(layers,ref,version,c("panel","kind","x","y"),c("x","y"),6e-10)
}
tests$dna <- compare_tables(dna[setdiff(names(dna),"uses")],
   file.path(reference,"plotted_dna.tsv"),"DNA",c("arm","pair"),fields,6e-10)
tests$interval <- compare_tables(forest[setdiff(names(forest),"y")],
   file.path(reference,"plotted_sensitivity.tsv"),"intervals",NULL,c("effect","lo","hi"),6e-10)
save_comparison(do.call(rbind,tests),"verification/external/59m.tsv")
