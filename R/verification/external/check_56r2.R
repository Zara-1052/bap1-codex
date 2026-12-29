# Rscript verification/external/check_56r2.R
# Independent calculation of the Mantel-Haenszel estimator. Compare
# with the original cross-check on each observed assay, first screen
# and full genome, plus known simulated within-word odds ratios.
source("56_direction/within_word_odds.R")
source("verification/core/compare.R")
table_model <- reticulate::import("statsmodels.stats.contingency_tables",convert=FALSE)$StratifiedTable
MH <- function(x,y) {
  keys <- c("high_only","low_only")
  use <- x[,"n"]>0 & y[,"n"]>0 & rowSums(x[,keys]+y[,keys])>0
  two <- array(0,c(2,2,sum(use)))
  two[1,,] <- t(x[use,keys,drop=FALSE])
  two[2,,] <- t(y[use,keys,drop=FALSE])
  fit <- table_model(two,shift_zeros=FALSE)
  log2(reticulate::py_to_r(fit$oddsratio_pooled))
}
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(1474L)
offset <- array_from_file(rng$normal(size=231L))
t <- array_from_file(rng$uniform(-4,4,size=reticulate::tuple(2L,231L)))
n <- array_from_file(rng$integers(1L,25L,size=reticulate::tuple(2L,231L)))
observed <- function(i,delta) {
  q <- plogis(t[i,])
  p <- plogis(t[i,]+offset+delta)
  cbind(n=n[i,],high_only=p*(1-q)*n[i,],low_only=(1-p)*q*n[i,])
}
for (delta in c(0,1.2)) {
  x <- observed(1L,delta)
  y <- observed(2L,0)
  ratio <- pool_motifs(x,y)[1:2]
  stopifnot(max(abs(ratio-delta/log(2)))<=1e-8,abs(MH(x,y)-ratio[2])<1e-8)
  print(ratio)
}
out <- list()
for (stage in discordant_series) {
  path <- file.path(direction_tables,"discordant",paste0(stage,".rds"))
  estimates <- read_tsv(file.path(direction_tables,paste0("discordant_",stage,"_estimates.tsv.gz")))
  cells <- readRDS(path)
  for (rule in unique(estimates$rule)) for (class_name in channel_rules) {
    block <- function(j,group) word_blocks(cells[[paste(rule,j,class_name)]]$values[[paste(11,group)]])$total
    a <- block(1,"gain")
    b <- block(1,"loss")
    c <- block(2,"gain")
    d <- block(2,"loss")
    methods <- c("1"=MH(a,b),"2"=MH(c,d),"1vs2"=MH(a,d),"2vs1"=MH(c,b),joint=MH(a+c,b+d))
    m <- estimates[estimates$screen==11 & estimates$omit==0 & estimates$rule==rule &
                       estimates$class_name==class_name,]
    expected <- m$MH[match(names(methods),m$animal)]
    out[[length(out)+1L]] <- data.frame(stage,rule,class_name,animal=names(methods),R=expected,
          independent=as.numeric(methods),abs_error=abs(expected-as.numeric(methods)))
  }
}
report <- do.call(rbind,out)
write_precise(report,"verification/external/56r2.tsv")
stopifnot(max(report$abs_error)<1e-8)
cat(nrow(report),"independent per-motif odds comparisons, maximum discrepancy",max(report$abs_error),"\n")
