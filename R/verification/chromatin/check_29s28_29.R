source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29s.R")
side_check("29s28_parts","redistribution_plot_parts.tsv",c("region","age","metric"),
     c("loci","any_zero"),c("estimate","chr_lo","chr_hi"))
side_check("29s28_fixed","redistribution_plot_fixed.tsv",c("region","age","method"),
     "n",c("estimate","low","high","chr_low","chr_high"))
side_check("29s28_samples","redistribution_plot_samples.tsv",c("sample","region"),"n")
# Compare the first and revised plotting offsets independently.
order <- c("inner","near","outer","gene")
y <- old("redistribution_plot_samples.tsv")
for (initial in c(TRUE,FALSE)) {
  suffix <- if (initial) "first" else "final"
  y[,center:=match(region,order)-1L+c(-.214,.214)[match(age,c("early","adult"))]+
                              c(-.086,.086)[match(condition,c("ctrl","mut"))]]
  half <- if (initial) .043 else .058
  y[,x:=center+c(-half,-half/3,half/3,half),by=.(region,age,condition)]
  y[,size:=if (initial) 28 else 23]
  x <- new("redistribution_dots.tsv")
  if (initial) x[,c("x","size"):=list(original_x,original_size)]
  compare_tables(paste0("29s29_dots_",suffix),x[,names(y),with=FALSE],y,c("sample","region"),
                 c("x","center","measure"),atol=2e-10)
  expected <- old("redistribution_plot_parts.tsv")
  within <- expected[metric=="within"]
  expected[,within:=within$estimate[within[expected,on=c("age","region"),which=TRUE]]]
  expected[,y:=match(region,rev(order))-1L]
  expected[,first:=ifelse(metric=="amount",within,0)]
  expected[,last:=first+estimate]
  expected[,text_size:=ifelse(!initial & abs(estimate)<.075,6.5,9.4)]
  expected[,label:=sprintf("%.2f",estimate)]
  bars <- new("redistribution_bars.tsv",chars="label")
  if (initial) bars[,text_size:=original_size]
  compare_tables(paste0("29s29_bars_",suffix),bars[,!"original_size"],expected,c("region","age","metric"),
          c("estimate","chr_lo","chr_hi","within","first","last"),atol=2e-10)
  name <- if (initial) "redistribution_initial" else "redistribution"
  path <- file.path("29_sides/figures",paste0(name,".pdf"))
  stopifnot(file.size(path)>10000)
}

