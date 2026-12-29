# Rscript verification/external/check_85r1215.R
# Exact keys, allocation sizes, joint signs, interval zero crossings
# and test wins. Allow 1e-9 prediction error per bin and 2e-8 for
# chromosome sums of squares across SVD implementations, 1e-10 for
# effects and the original 13-place display in each printed file.
suppressPackageStartupMessages(library(dplyr))
source("verification/external/region_review.R")
source("85_region_review/linear_knots.R")
d <- review_design(TRUE)
tests <- list()
tests <- c(tests,review_tables("shape_gains",c("exposure","base","outcome","addition"),
              c("Q2_before","Q2_after","delta","genome_lo","genome_hi")),
       review_tables("shape_chrom",c("exposure","base","outcome","test_chrom"),
                     c("sst","base_sse","linear_sse","curve_sse"),limit=2e-8),
       review_tables("training_knots",c("exposure","test_chrom"),paste0("p",knot_percent)))
n <- 0
for (exposure in exposure_fields) {
  ref <- captured(paste0("shape_",exposure),forecasts)
  stopifnot(all(d$chrom==ref$chrom),all(d$start==ref$start))
  values <- ref[setdiff(names(ref),c("chrom","start"))]
  estimates <- matrix(NA_real_,nrow(d),ncol(values),dimnames=list(NULL,names(values)))
  for (base in c("alone","chromatin_RNA_PC")) {
    file <- file.path(review_fits,paste0("curve_",exposure,"_",base,".rds"))
    controls <- if (base=="alone") character() else read_design("raw")$models$all
    fit <- readRDS(file)
    for (chr in autosomes) {
      i <- d$chrom==chr
      x <- curve_design(d[i, ],exposure,controls,fit[[chr]]$knots)
      for (j in 0:2) {
        p <- curve_forecast(fit[[chr]]$models[[j+1L]],x)
        estimates[i,paste(base,j,0:3,sep="_")] <- p
      }
    }
  }
  stopifnot(!anyNA(estimates))
  n <- n+length(estimates)
  tests[[exposure]] <- compare_tables(as.data.frame(estimates),values,paste(exposure,"forecast"),
                                       NULL,names(values),1e-9)
}
cat(n,"held curve estimates\n")
effects <- saved("shape_zero_changes.tsv")
stopifnot(!any(effects$sign_changed | effects$interval_changed | effects$wins_changed))
key <- c("exposure","base","outcome","addition")
decisions <- function(z) data.frame(z[key],sign=sign(z$delta),lo=sign(z$genome_lo),hi=sign(z$genome_hi))
tests$curve <- compare_tables(decisions(saved("shape_gains.tsv")),decisions(captured("shape_gains",forecasts)),
                             "curve decisions",key)
tests <- c(tests,review_tables("signs",c("second","scope","signs"),
       c("top_fraction","rest_fraction","difference","diff_lo","diff_hi","ratio","ratio_lo","ratio_hi"),components))
x <- saved("sign_membership.tsv.gz")
top <- rank(d$emseq_CAC,ties.method="average")/nrow(d)>.99
stopifnot(identical(top,x$top),sum(top)==857L)
for (second in c("share","H")) for (scope in c("average","batch1","batch2","both")) {
  samples <- switch(scope,average="F",batch1="F1",batch2="F2",both=c("F1","F2"))
  column <- function(name) as.matrix(d[paste(samples,name,sep="_")])
  truth <- list(T_up=column("T")>0,second_down=column(second)<0,
                T_up_second_down=column("T")>0 & column(second)<0,
                T_down_second_up=column("T")<0 & column(second)>0,
                M_up_second_down=column("M")>0 & column(second)<0)
  for (term in names(truth)) {
    pass <- apply(truth[[term]],1,all)
    stopifnot(all(pass==x[[paste(second,scope,term,sep="_")]]))
  }
}

# The synthesis used a distinct order of subtraction in supporting().
# Directly compare both female outcomes and their reported summary.
pool <- function(i) {
  h <- d[[paste0("H",i)]]
  cbind(T=d[[paste0("T",i)]],share=100*h/(h+d[[paste0("M",i)]]))
}
y <- (pool(12)+pool(13)-pool(8)-pool(9))/2
rr <- cor(d[c("emseq_CAC","P13_change")],y)
print(rr)
stopifnot(max(abs(y-as.matrix(d[c("F_T","F_share")])))<1e-10,
          max(abs(rr-matrix(c(.39190404,.00877907,.03689119,.4393179),2,byrow=TRUE)))<1e-7,
          abs(det(rr)-.17184659)<1e-7,sum(y[,1]>0 & y[,2]<0 & top)==581L)
metrics <- c("min_x","max_x","mean_x","effect","low","high","F1","F2","pearson_r","spearman_rho")
key <- c("exposure","response","percentile_lo","percentile_hi")
tests <- c(tests,review_tables("figure",key,metrics,components))
fig <- saved("figure.tsv")
stopifnot(max(abs(fig$effect-(fig$F1+fig$F2)/2))<1e-10)
points <- read_tsv(file.path(region_review,"figures/plot_points.tsv"))
orig <- captured("figure")
expected <- bind_rows(lapply(c("F1","F2"),function(batch) {
  pos <- orig$percentile_mid+if (batch=="F1") -.45 else .45
  data.frame(orig[c("exposure","response","percentile_mid")],batch,x=pos,y=orig[[batch]])
}))
tests$points <- compare_tables(points,expected,"batch markers",NULL,"y",1e-10)
save_comparison(do.call(rbind,tests),"verification/external/85r1215.tsv")
