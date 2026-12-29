source("verification/chromatin/discussion/check_display.R")

root <- "../investigations/polycomb/results"
old <- function(name) fread(file.path(root,name),na.strings=c("NA",""))
w <- fresh("three_weights")
earlier <- old("residue_genes_initial_weights.tsv.gz")[population=="all" & selection=="confirmed" & reference=="others"]
# 29re09's unpenalized logistic fit. Require identical arm support
# and the 1e-10 bound for individual overlap weights.
for (label in c("direct","matched")) {
  x <- w[,.(landmark,id=id10,higher=get(paste0(label,"_higher")),comparison=get(paste0(label,"_comparison")))]
  compare_tables(paste0("97c21b_",label),x,earlier[method==label,names(x),with=FALSE],c("id","landmark"),
       c("higher","comparison"),atol=1e-10,thresholds=list(higher=0,comparison=0))
}
rates <- fresh("three_risks")
y <- old("residue_genes_initial_events.tsv")[population=="all" & selection=="confirmed" &
     reference=="others" & event=="adult_genotype_down",names(rates),with=FALSE]
# As in 29re09, 1e-9 + 1e-10 relative for propagated estimates,
# intervals and effective sizes. Threshold on equality of risk is 1.
compare_tables("97c21b_risks",rates,y,"method",c("high_fraction","low_fraction",
     "high_ess","low_ess","ratio","ratio_low","ratio_high"),atol=1e-9,rtol=1e-10,
      thresholds=list(ratio=1,ratio_low=1,ratio_high=1))
p <- fresh("three_plot")
fig <- old("residue_plot_combinations.tsv")
stopifnot(identical(p$code,fig$code))
compare_tables("97c21b_plot",p[,names(fig),with=FALSE],fig,"code",c("rate","chr_low","chr_high"),atol=1e-13)
compare_tables("97c21b_glyphs",p[,.(code,me1=K27me1,tri=K36me3,di=K36me2)],
       old("residue_rotation_combinations.tsv")[,.(code,me1,tri,di)],"code")
draws <- readRDS(file.path(tables,"three_draws.rds"))
stopifnot(all(rowSums(draws)==ncol(draws)),nrow(draws)==3000L)
cat("PCG64 multinomial draws regenerated. No source realization was supplied. Interval endpoints compared.\n")
a <- rates[method=="direct"]
b <- rates[method=="matched"]
file <- "three_risks.tsv"
cells <- list(
 claim("S16n1","comparison combination count","seven",sum(p$code!=7),-1,"three_plot.tsv","groups",target=7),
 claim("S16n3","raw risk ratio","2.67",a$ratio,2,file,"risk ratio"),
 claim("S16n3","weighted risk ratio","1.50",b$ratio,2,file,"risk ratio"),
 claim("S16n3","weighted lower","1.20",b$ratio_low,2,file,"risk ratio"),
 claim("S16n3","weighted upper","1.84",b$ratio_high,2,file,"risk ratio"),
 claim("K116","observed ratio","2.67",a$ratio,2,file,"risk ratio"),
 claim("K116","weighted ratio","1.50",b$ratio,2,file,"risk ratio"))
save_checks("97c21b",do.call(rbind,cells))

