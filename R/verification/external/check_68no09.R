# Rscript verification/external/check_68no09.R
# Independently recover labels, animal offsets and row positions from
# the original 10-digit export. Numerical content tested in 68no05.
source("verification/external/nano_compare.R")
d <- read_tsv(file.path(nano_reference,"orientation_figure.tsv"))
points <- data.table::fread("68_orientation/figures/orientation_positions.tsv",data.table=FALSE,
          colClasses=c(label="character",favored_label="character",partner_label="character"))
center <- rep(c(3.65,2.64,1.155,.145),each=3)
y <- center+rep(c(.247,0,-.247),4)
stopifnot(nrow(d)==12,all(d$channel==points$channel),all(d$pattern==points$pattern),all(d$arm==points$arm),
   max(abs(points$y-y))<1e-12,max(abs(points$CBM2_y-y-.08))<1e-12,
   max(abs(points$CBM3_y-y+.08))<1e-12,max(abs(points$label_x-d$hi-.30))<1e-8,
   all(points$label==sprintf("%+.2f",d$difference)),all(points$favored_label==sprintf("%.1f",d$preferred)),
   all(points$partner_label==sprintf("%.1f",d$partner)),all(d$lo>= -4.75 & d$hi<=11.9),
   all(d$preferred[d$channel=="T"]>=31 & d$partner[d$channel=="T"]<=49.8))
cat("All twelve offsets and labels agree with the two-mouse source.\n")
