# Rscript verification/rna/check_94n_text.R in mariner_env from research/R.
source("verification/rna/scale_checks.R")
notes <- readLines(file.path(validation,"README.md"))
numbers <- function(line) {
  text <- gsub("−","-",notes[line],fixed=TRUE)
  regmatches(text,gregexpr("[+-]?[0-9]+[.][0-9]+",text))[[1]]
}
row <- function(line,x,index=seq_along(x)) {
  y <- numbers(line)[index]
  if (anyNA(y) || anyNA(x) || length(x)!=length(y)) {print(list(line,x,y));stop("Check source positions")}
  places <- nchar(sub(".*[.]","",y))
  data.frame(line,field=index,written=y,unrounded=x,direct=sprintf("%.*f",places,x),
             match=round(x,places)==as.numeric(y),same_direction=sign(x)==sign(as.numeric(y)))
}
bins <- subset(read_scale("background_bins.tsv"),width==15000)
ten <- subset(read_scale("background_bins.tsv"),width==10000)
reports <- list()
for (k in 1:3) {
  z <- bins[[c("x_rle","x_tmm","x_median")[k]]]
  reports[[k]] <- row(103+k,c(z,mean(z)))
}
reports[[4]] <- row(107,c(mean(ten$x_rle),mean(ten$x_tmm)))
sizes <- subset(read_scale("background_bins_libraries.tsv"),width==15000)
reports[[5]] <- row(109,c(range(sizes$log2_depth_over_sf[sizes$genotype=="mut"]),
                          range(sizes$log2_depth_over_sf[sizes$genotype=="ctrl"])))
scale <- read_scale("scale_by_date.tsv")
reports[[6]] <- row(110,c(mean(scale$rle-scale$lab),mean(scale$tmm-scale$lab),mean(scale$ecoli)))
ref <- subset(read_scale("sibling_offsets.tsv"),version=="original")
reports[[7]] <- row(111,c(ref$chapter_24[1:4],ref$this_review[1:4],ref$chapter_24[5:8],ref$this_review[5:8]))
totals <- subset(read_scale("totals.tsv"),version=="historical")
detail <- subset(read_scale("by_date.tsv"),version=="historical")
for (k in 1:4) {
  label <- c("me3_only","quiet","ov_down","active")[k]
  d <- subset(totals,field==label)
  methods <- if (label=="ov_down") c("tmm","rle") else c("rle","tmm")
  values <- d$total[match(methods,d$scale)]
  if (label=="me3_only") values <- c(values,subset(detail,field==label & scale=="rle")$total)
  reports[[7+k]] <- row(116+k,c(values,d$total[d$scale=="lab_printed"]))
}
classes <- c("ov_up","active","me3_only","ov_down")
d <- subset(detail,scale=="depth")
for (k in 1:4) {
  value <- d$share[d$field==classes[k]]
  reports[[11+k]] <- row(135+k,c(mean(value),value))
}
z <- subset(read_scale("class_scenarios.tsv"),version=="historical" & field!="quiet")
totals_at <- function(name) {
  d <- z[z$scenario==name,]
  d$total[match(classes,d$field)]
}
reports[[16]] <- row(141,c(-totals_at("depth 0"),totals_at("lab -0.276"),totals_at("E. coli +0.225"),
             totals_at("ESC 1.5x, b=0")),c(1:4,6:17))
interval <- subset(detail,field=="me3_only" & scale=="rle")
reports[[17]] <- row(143,c(totals_at("lab -0.276")[3],totals_at("depth 0")[3],range(interval$total)))
grid <- subset(read_scale("epitope_to_total.tsv"),b!=.2)
reports[[18]] <- row(150,c(1.5,grid$x[grid$F==1.5]))
reports[[19]] <- row(151,grid$x[grid$F==2])
lab <- subset(detail,field=="active" & scale=="lab_printed")
reports[[20]] <- row(154,c(mean(lab$total),lab$share[1],lab$x[1],lab$total),2:8)
p <- read_scale("paired_precision.tsv")
reports[[21]] <- row(177,c(p$difference_sd[1],p$d[1],p$alpha[1]),2:4)
reports[[22]] <- row(178,p$reaction_sd[1])
reports[[23]] <- row(179,c(p$observed_sd[1],p$reaction_sd[1]))
checked <- do.call(rbind,reports)
print(table(checked$match))
print(subset(checked,!match))
write_precise(checked,file.path(proof,"94n_secondary_display.tsv"))
stopifnot(all(checked$same_direction))
cat(nrow(checked),"values compared without intermediate rounding\n")
