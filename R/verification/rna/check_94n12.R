# Rscript verification/rna/check_94n12.R from research/R in mariner_env.
source("verification/rna/scale_checks.R")
points <- read_scale("plot_means.tsv")
curve <- read_scale("plot_background.tsv")
limits <- read_scale("plot_crossings.tsv")
record <- subset(read_scale("date_effects.tsv",alternate),mark==assay)
means <- colMeans(record[unique(points$field)])
source_lab <- read_target("offset_summary.tsv","../investigations/ub_composition/lab_trace/results")
x <- subset(read_target("background_bins.tsv"),width==15000)
scales <- c(depth=0,lab=source_lab$lab_offset_log2_total_rnorm[source_lab$date=="mean"],
            rle=mean(x$x_rle),tmm=mean(x$x_tmm))
raw <- list()
raw$points <- part4("all class means",points$total,means[points$field]+scales[points$scale],
                   1e-10,sign_test=TRUE)
raw$curve <- part4("all loss-class curves",curve$change,
                   log2(2^means["ov_down"]*(curve$F-curve$b*(curve$F-1))),1e-10,sign_test=TRUE)
raw$cut <- part4("all zero limits",limits$largest_b,
              (limits$F-exp(-means["ov_down"]*log(2)))/(limits$F-1),1e-12)
figure <- file.path(figures,"scale_choice.pdf")
text <- paste(system2("pdftotext",c(figure,"-"),stdout=TRUE),collapse=" ")
stopifnot(all(vapply(sprintf("%.1f%%",100*limits$largest_b),grepl,TRUE,x=text,fixed=TRUE)))

# The table in review section 5 prints three rounded x inputs.
# Compare each entry directly to the printed assumptions, the later
# verification defaults and the recalculated values, not to a looser
# agreement criterion inferred from observed differences.
lines <- readLines(file.path(study,"review.md"))
illustration <- subset(read_scale("review_illustration.tsv"),version=="historical")
reconstruction <- list()
for (i in 1:4) {
  id <- c("ov_up","active","me3_only","ov_down")[i]
  z <- subset(illustration,field==id)
  printed <- trimws(strsplit(lines[138+i],"|",fixed=TRUE)[[1]][3:7])
  values <- as.numeric(gsub("−","-",printed,fixed=TRUE))
  stopifnot(length(values)==5L,!anyNA(values))
  places <- nchar(sub(".*[.]","",printed))
  effects <- function(val) c(z$share[1],z$break_even[1],val)
  d <- data.frame(line=138+i,field=id,column=c("share","break_even",z$scenario),
       printed=values,places,literal=effects(z$literal),secondary=effects(z$secondary),full=effects(z$from_data),
       rounded_ratio=effects(z$from_ratio))
  d$literal_agrees <- round(d$literal,places)==d$printed
  d$secondary_agrees <- round(d$secondary,places)==d$printed
  d$full_agrees <- round(d$full,places)==d$printed
  d$ratio_agrees <- round(d$rounded_ratio,places)==d$printed
  d$changed_sign <- sign(d$full)!=sign(d$printed)
  reconstruction[[i]] <- d
}
comparison <- do.call(rbind,reconstruction)
print(comparison[!comparison$literal_agrees | !comparison$full_agrees,])
write_precise(comparison,file.path(proof,"94n08b_report.tsv"))
raw$signs <- part4("displayed directions",comparison$changed_sign,rep(FALSE,nrow(comparison)))
scale_summary(raw,"12")
