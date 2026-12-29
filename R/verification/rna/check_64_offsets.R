# Rscript verification/rna/check_64_offsets.R from research/R
source("verification/rna/atac_checks.R")
folder <- "64_atac/read_models/reported"
log64 <- function(label) trimws(readLines(file.path(study64,"verify/logs",paste0(label,".log"))))
checks <- list()
lines <- function(x,y,name) compare_sheet(data.frame(line=x),data.frame(line=y),name)
for (name in c("v6_library_offsets.tsv","v10_frip_offsets.tsv")) {
  checks[[name]] <- compare64(name,verify64,folder,atol=0,rtol=0)
}
n <- sum(read64("offset_peaks.tsv",folder)$eligible)
v6 <- log64("v6_de")
x <- read64("offset_uncertainty.tsv",folder)
raw <- subset(x,version=="full")
d <- subset(x,version=="four_decimals")
tests <- sprintf("%s mut-ctrl %+.3f (SE %.3f, Welch p %.3g; n %d v %d)",
          ifelse(raw$scope=="pooled","pooled:",paste("date",raw$scope,":")),
          raw$mut_minus_ctrl,raw$se,raw$p,raw$n_mut,raw$n_ctrl)
checks$tests <- lines(c(sprintf("Per-library offset on the library-size scale (median over %d peaks with mean CPM>1):",n),
   tests),grep("Per-library offset|Welch",v6,value=TRUE),"offset tests")
shifts <- read64("normalization_shifts.tsv",folder)
checks$normalization <- lines(sprintf("%s on peak counts: mean log2 norm factor mut - ctrl = %+.4f",
    sub("^nf_","",shifts$field),shifts$mut_minus_ctrl),
    grep("mean log2 norm factor",v6,value=TRUE),"v6 normalization shift")
p <- read64("effect_coverage.tsv",folder)
stopifnot(all(is.na(p$r_printed)),all(p$n-p$usable==1L))
v10 <- log64("v10_small")
w <- read64("heatmap_widths.tsv")
checks$widths <- lines(sort(sprintf("%s rows %d BED width>400: %d max %d",w$artifact,w$rows,w$wide,w$max)),
    sort(grep("BED width",v10,value=TRUE)),"plotted interval widths")
checks$pooled <- lines(sprintf("Spearman(offset, FRiP) = %.3f  Spearman(offset, chrM) = %.3f",
   d$r_frip[1],d$r_chrM[1]),grep("Spearman",v10,value=TRUE),"pooled offset correlations")
v14 <- log64("v14_tail_chrM")
records <- c(sprintf("date %s: Spearman(offset, chrM) = %+.3f (n=6)",d$scope[-1L],d$r_chrM[-1L]),
  sprintf("%s: mean log2(1-chrM) mut - ctrl = %+.4f",d$scope,d$nonM_shift),
  sprintf("%s: %+.3f (SE %.3f, df %.1f, 95%% CI %+.3f to %+.3f)",d$scope,d$mut_minus_ctrl,
           d$se,d$df,d$low,d$high))
checks$intervals <- lines(records,grep("^date |^pooled:|^250",v14,value=TRUE),"v14 rounded Welch and chrM")
v4 <- log64("v4_shape")
tails <- read64("tails.tsv")
centres <- read64("centres.tsv")
called <- read64("selected_tails.tsv")
quantiles <- read64("fold_quantiles.tsv")
threshold <- function(x) ifelse(x==.75,"0.75",sprintf("%.1f",x))
records <- c()
for (run in c("full","summit")) {
  s <- centres[centres$run==run,]
  records <- c(records,sprintf("== %s: n=%d median Fold=%+.4f mode=%+.3f median(Conc>median)=%+.4f",
      ifelse(run=="full","full-peak",run),s$regions,s$median,s$mode,s$above_median_conc))
  for (rule in c("raw","median","mode")) {
    z <- tails[tails$run==run & tails$rule==rule,]
    pieces <- sprintf("|x|>%s: %d up / %d down (up share %.3f)",threshold(z$threshold),
                      z$up,z$down,z$up_share)
    name <- if (rule=="raw") rule else paste0(rule,"-centred")
    records <- c(records,sprintf("%-15s %s",name,paste(pieces,collapse="; ")))
  }
  t <- called[called$run==run,]
  q <- quantiles$fold[quantiles$run==run]
  records <- c(records,sprintf("FDR<0.05 calls: %d; up share raw %.3f; after median-centring %.3f; after centring and |x|>0.5 up %d down %d",
      t$n,t$raw_gain,t$centered_gain,t$gain_half,t$loss_half),
      paste0("quantiles of median-centred Fold (1,5,25,75,95,99%): [",paste(round(q,3),collapse=", "),"]"))
}
checks$shape <- lines(records,grep("^==|^raw |^median-|^mode-|^FDR|^quantiles",v4,value=TRUE),"two-run shape")
records <- character()
for (rule in c("raw","rounded","small","medium","large")) {
  z <- tails[tails$run=="full" & tails$rule==rule & tails$threshold!=.75,]
  pieces <- sprintf("|x|>%s: %d/%d up share %.3f",threshold(z$threshold),z$up,z$down,z$up_share)
  y <- z[z$threshold==1,]
  records <- c(records,sprintf("centre %+.3f: %s; FDR<0.05 & |x|>1: %d/%d (%.3f)",y$offset,
             paste(pieces,collapse="; "),y$called_up,y$called_down,y$called_share))
}
checks$recentering <- lines(records,grep("^centre",v14,value=TRUE),"five fixed offsets")
write_checks(do.call(rbind,checks),"verification/rna/64_offsets.tsv")
