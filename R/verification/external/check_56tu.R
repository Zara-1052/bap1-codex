# Rscript verification/external/check_56tu.R
source("verification/external/direction_checks.R")
fig <- "56_direction/figures"
# The plot sources re-read estimates rounded to 11 significant digits
# for the matched mouse table and 10 elsewhere. Bound by half a last
# digit with 1e-9 absolute for accumulated numerical differences.
tests <- list()
files <- list(figure_normal_mice=c("stage","age","animal","class_name","arm"),
             figure_discordance=c("series","rule","class_name","animal","metric"),
             figure_source_groups=c("category","mode","source","class_name","arm"),
             figure_age_chemistry=c("sample","position","form"))
for (name in names(files)) {
  historical <- read_tsv(file.path(original_direction,paste0(name,".tsv")))
  exact <- grep("^(n_|eligible|in_matched|motifs|cells|mass|scarce)",names(historical),value=TRUE)
  tests[[name]] <- direction_file(name,NULL,files[[name]],1e-9,
            if (name=="figure_normal_mice") 5e-11 else 5e-10,exact,c("value","lo","hi"),fig)
}
# Compare the actual categorical ordering, horizontal shifts and label
# values with the figure scripts. No two animals may share an x position
# within a given panel and group.
get <- function(name) read_tsv(file.path(fig,paste0(name,".tsv")))
points <- get("mouse_positions")
labels <- get("mouse_averages")
fmt <- function(v) sub("-","−",sprintf("%+.1f",v),fixed=TRUE)
for (i in seq_len(nrow(labels))) {
  a <- labels[i,]
  p <- points[points$class_name==a$class_name & points$age==a$age & points$arm==a$arm,]
  mid <- match(a$age,c("7w","8w","79w"))-1+if (a$arm=="gain") -.16 else .16
  stopifnot(nrow(p)==2L,all(p$x[order(p$animal)]==mid+c(-.047,.047)),fmt(mean(p$value))==a$label)
}
cells <- get("nucleus_positions")
sources <- unique(cells$source)
stopifnot(nrow(cells)==28,all(cells$x==match(cells$source,sort(sources,method="radix"))-1L))
odds <- get("discordance_positions")
stopifnot(all(odds$y==match(odds$display,c("7 weeks • WGBS","8 weeks • nanopore","Granule nuclei",
       "79 weeks • WGBS"))-1+ifelse(odds$class_name=="both",.12,-.12)))
raw <- read_tsv(file.path(original_direction,"figure_age_chemistry.tsv"))
dots <- get("age_points")
means <- get("age_means")
bars <- get("age_gaps")
lookup <- function(z) paste(z$sample,z$position,z$form)
stopifnot(nrow(raw)==84L,nrow(dots)==24L,nrow(means)==12L,nrow(bars)==6L,
          all(raw$n_min==104572L),all(raw$n_max==110615L),
          all(bars$label==fmt(raw$value[match(lookup(bars),lookup(raw))])),
          max(abs(dots$value-raw$value[match(lookup(dots),lookup(raw))]))<1e-7)
stopifnot(max(abs(as.numeric(means$label)-round(raw$value[match(lookup(means),lookup(raw))],1)))<1e-12)
for (name in c("orientation","chemistry_age")) {
  pdf <- file.path(fig,paste0(name,".pdf"))
  messages <- system2("pdfinfo",pdf,stdout=TRUE)
  stopifnot(any(grepl("^Pages: +1$",messages)))
}
cat("Checked 24 normal points, 12 mean labels, 14 source pairs, 8 odds, 24 age points and 6 bars\n")
save_comparison(do.call(rbind,tests),"verification/external/56tu.tsv")
