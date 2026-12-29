# Rscript verification/external/check_68nm09.R
# The source export copies ten-digit slopes. Compare positions,
# labels and both component terms in addition to plotted estimates.
source("verification/external/nano_compare.R")
folder <- "68_amount/figures"
keys <- c("group","version","kind","sample","model","predictor","outcome")
ev <- compare_nano(folder,"composition_figure.tsv",keys,interval_fields,3e-9,5.1e-10)
a <- data.table::fread(file.path(folder,"composition_positions.tsv"),data.table=FALSE,
                       colClasses=c(label="character"))
b <- read_tsv(file.path(nano_reference,"composition_figure.tsv"))
b <- subset(b,outcome %in% c("T","H","share_weighted"))
point <- function(x) do.call(paste,x[keys])
b <- b[match(point(a),point(b)),]
limits <- rbind(c(-7.25,1.3),c(-3.4,2.25),c(-.65,4.4))
stopifnot(nrow(a)==54L,all(a$y==match(b$group,c("loss","gain","stable"))-1+
     c(mice=0,CBM2=.17,CBM3=-.17)[b$sample]),
     all(a$label[a$sample=="mice"]==sprintf("%+.2f",b$value[b$sample=="mice"])),
     all(a$value>=limits[a$panel,1] & a$value<=limits[a$panel,2]),
     all(a$label_x[a$sample=="mice"]<limits[a$panel[a$sample=="mice"],2]))
save_comparison(ev,"verification/external/68nm09.tsv")
