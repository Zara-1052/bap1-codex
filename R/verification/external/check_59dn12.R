# Rscript verification/external/check_59dn12.R
source("59_cerebellar_dnmt/cerebellar_profiles.R")
source("verification/external/cerebellar_checks.R")
figure <- "59_cerebellar_dnmt/figures"
# Original plot read ten-digit estimates. Limit differences to half a
# printed digit plus 1e-9 for the underlying regression calculation.
keys <- c("mode","group","sample","metric","panel")
numbers <- c("value","lo","hi","se","screen_min","screen_max")
check <- dnmt_file("figure",NULL,keys,numbers,1e-9,5e-10,figure,c("value","lo","hi"))
file <- read_tsv(file.path(cerebellar_reference,"figure.tsv"))
points <- read_tsv(file.path(figure,"library_points.tsv"))
bars <- read_tsv(file.path(figure,"slope_intervals.tsv"))
region <- match(points$group,c("gain","gain_KR","gain_Aclow","gain_neither_noac","stable","loss"))
step <- c(-.16,.05,-.05,.16)[match(points$sample,dnmt_names)]
stopifnot(nrow(points)==24L,all(points$y==region-1+step))
prior <- subset(file,panel=="B")
stopifnot(nrow(bars)==7L,all(bars$y==c(0,1,2,3.85,4.85,5.85,6.85)),
          identical(bars$mode,prior$mode),identical(bars$group,prior$group),identical(bars$metric,prior$metric),
          all(bars$text==sub("-","−",sprintf("%+.2f",prior$value),fixed=TRUE)))
stopifnot(any(grepl("^Pages: +1$",system2("pdfinfo",file.path(figure,"gabel.pdf"),stdout=TRUE))))
save_comparison(check,"verification/external/59dn12.tsv")
