# Rscript verification/external/check_97cf07.R
# Check support exactly and mean signal at floating-point accuracy.
# Source reads are float32 and the only operations here are summation
# and division by at most 780. Allow 2e-12 signal units and 1e-13 relative.
source("verification/core/compare.R")
source("shared/precision.R")
suppressPackageStartupMessages({
    library(dplyr)
    library(xml2)
})
d <- "97_conference/tables"
v <- "verification/external"
fresh <- file.path(v,"iterations/97",Sys.getenv("BAP1_BROWSER_CHECK","browser1"))
original <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c",
    "biomodal/downstream/plots/visualizations/79_methylation_phenotype/79f_syt1_browser/79f_syt1_browser.svg")
x <- read_tsv(file.path(d,"browser_bins.tsv.gz"))
independent <- read_tsv(file.path(fresh,"bins.tsv"))
check <- compare_tables(x[names(independent)],independent,"signal and denominators",
             c("track","bin"),"level",atol=2e-12,rtol=1e-13)
save_comparison(check,file.path(v,"97cf07.tsv"))
# An independently retained vector shows the same locus in a different
# track order. Use printed mm10 limits, scaling and panel bounds. Allow
# 0.015 drawing units for a two-decimal baseline plus a rounded result
# and a rounded track height. The slide screenshot is checked separately.
doc <- xml_ns_strip(read_xml(original))
xy <- xml_attr(xml_find_all(doc,"//polygon"),"points")
shapes <- lapply(xy,function(s) matrix(as.numeric(unlist(strsplit(s,"[ ,]+"))),ncol=2,byrow=TRUE))
shapes <- Filter(function(m) nrow(m)==1002L,shapes)
stopifnot(length(shapes)==10L)
profile <- read_tsv(file.path(d,"browser_tracks.tsv.gz"))
labels <- c(rep("5mC",4),rep("5hmC",4),rep("H2AK119ub",2))
tracks <- rep(c("average_ctrl","average_mut","increase","decrease"),length.out=10L)
zero <- vapply(shapes,function(m) m[1,2],0)
# At this saved release the two baselines are separated by 1.10 row
# heights. Split-difference rows use half a 1.0 row above and below
# zero. Test every coordinate and keep discrepancies for inspection.
height <- mean(zero[c(2,6,10)]-zero[c(1,5,9)])/1.1
checks <- list()
for (i in seq_along(shapes)) {
    a <- filter(profile,mark==labels[i]) %>% arrange(bin)
    p <- shapes[[i]][2:1001,]
    kind <- tracks[i]
    y <- if (kind=="increase") pmax(0,a$change)/200 else if (kind=="decrease")
          pmin(0,a$change)/200 else a[[kind]]/a$upper
    # A supplementary least squares slope diagnoses differences in the
    # graphical scale without modifying any predicted signal.
    slope <- coef(lm(p[,2] ~ y))[2]
    x <- 26.50 + (476.00-26.50)*(a$center-108280000)/780000
    checks[[i]] <- data.frame(mark=labels[i],kind,bin=a$bin,measured=y,
        height,indicated_height=unname(-slope),printed=p[,2],baseline=zero[i],
        x_error=x-p[,1],y_error=(zero[i]-height*y)-p[,2])
}
points <- bind_rows(checks)
audit <- points %>% group_by(mark,kind) %>% summarise(height=first(height),
   indicated_height=first(indicated_height),max_x=max(abs(x_error)),max_y=max(abs(y_error)),
   outside=sum(abs(x_error)>.015 | abs(y_error)>.015),.groups="drop")
print(audit)
write_precise(points,file.path(v,"97cf07_points.tsv.gz"))
write_precise(audit,file.path(v,"97cf07_drawing.tsv"))
