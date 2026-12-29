# From research/R run   Rscript verification/rna/check_11g2.R
source("verification/rna/check_table.R")
out <- "11_workbooks/tables"
ref <- "../reviews/final/rna"
points <- read.delim(file.path(out,"panel_versions_points.tsv"))
intervals <- read.delim(file.path(out,"panel_versions_intervals.tsv"))
products <- read.delim(file.path(ref,"cross_strata.tsv"))
means <- read.delim(file.path(ref,"cross_products.tsv"))
products <- subset(products,scale == "raw" & tolower(same_stage) == "true")
means <- subset(means,scale == "raw" & panel == "genes50")
checks <- list()
for (source in c("DESeq","workbook")) {
  for (age in c("P11–12","Adult")) {
    early <- age == "P11–12"
    p <- products[products$source == source & (grepl("^P1[12]_",products$left) == early), ]
    m <- means[means$source == source & means$metric == if (early) "p12_cross" else "adult_cross", ]
    stopifnot(nrow(p) == if (early) 3L else 10L,nrow(m) == 1L,abs(mean(p$product)-m$mean) < 1e-12)
    for (version in c("initial","final")) {
      k <- paste(version,source,age)
      ctr <- ifelse(source == "DESeq",2,1)+ifelse(early,1,-1)*ifelse(version == "initial",.145,.163)
      y <- if (version == "initial") ctr+seq(-.048,.048,length.out = nrow(p)) else ctr+.086+seq(-.043,.043,length.out = nrow(p))
      expected <- data.frame(p,version,age,center = ctr,y)
      checks[[k]] <- compare_sheet(points[points$version == version & points$source == source & points$age == age, ],
                                   expected,k)
      checks[[paste0(k," intervals")]] <- compare_sheet(intervals[intervals$version == version &
          intervals$source == source & intervals$age == age, ],data.frame(m,version,age,center = ctr),paste(k,"mean"))
    }
  }
}
write_checks(do.call(rbind,checks),"verification/rna/11g2.tsv")
