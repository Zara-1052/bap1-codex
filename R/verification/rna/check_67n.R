# From research/R after replay_67_effects.py and replay_67_atac.py
# Rscript verification/rna/check_67n.R
source("verification/rna/snp_checks.R")
replay <- "verification/rna/iterations/67_effects"
atac <- "verification/rna/iterations/67_atac"
initial <- "verification/rna/iterations/67n_original"
checks <- list()
key <- c("numerator","denominator","method","metric")
data.table::setDTthreads(1L)
for (file in c("atacmut1_indicators.tsv","intermediate_fraction_by_library.tsv","atac_mixture_nnls.tsv")) {
  x <- read67(file)
  y <- read67(file,replay)
  cutoff <- if (file=="atac_mixture_nnls.tsv") 1e-9 else 1e-12
  checks[[file]] <- compare_sheet(x,y,paste(file,"raw"),atol=cutoff,rtol=cutoff)
  checks[[paste(file,"pub")]] <- release67(file,x,digits=if (file=="atac_mixture_nnls.tsv") 3L else 4L)
}
for (path in c(initial,current67)) {
  for (file in c("atacmut1_sensitivity.tsv","atac_sensitivity_recomputed.tsv.gz","atac_loo_positions.tsv")) {
    x <- read67(file,path)
    y <- read67(file,replay)
    target <- if (file=="atacmut1_sensitivity.tsv") reference67 else review67
    digits <- if (file=="atac_sensitivity_recomputed.tsv.gz") 5L else 4L
    name <- paste(file,basename(path))
    checks[[name]] <- compare_sheet(x,y,name,atol=1e-9,rtol=1e-9,
      signed=c("d6","d5","delta_6v6","delta_5v6","change_pct","pos_mut1","pos_ctrl1"))
    check <- release67(file,x,target,digits=digits)
    check$table <- paste(name,"published")
    checks[[paste(name,"published")]] <- check
  }
  x <- read67("atac_values.tsv",path)
  y <- read67("values.tsv",atac)
  stopifnot(all(x$valid))
  checks[[paste(path,"inputs")]] <- compare_sheet(x[names(y)],y,paste(path,"all measured ratios"),key=key)
  x <- read67("atac_selection.tsv",path)
  old <- read67("atac_sensitivity_recomputed.tsv.gz",replay)
  y <- with(old,data.frame(old[key],threshold=2*sdc/sqrt(6),without=abs(d5)>2*sdc/sqrt(6),
                            all_six=abs(d6)>2*sdc/sqrt(6),direction_changed=sign(d6)!=sign(d5)))
  checks[[paste(path,"selection")]] <- compare_sheet(x,y,paste(path,"selection"),key=key)
  x <- read67("atac_loo_support.tsv.gz",path)
  y <- read67("support.tsv",atac)
  checks[[paste(path,"omit")]] <- compare_sheet(x,y,paste(path,"omission"),key=c(key,"lib"),
    signed=c("pos","delta"),atol=1e-9,rtol=1e-9)
  x <- read67("atac_paired_medians.tsv",path)
  names(x)[3:4] <- c("pos_mut1_median","chg_median")
  checks[[paste(path,"pair")]] <- compare_sheet(x,read67("pairs.tsv",atac),paste(path,"paired medians"),
                                               key=key[1:2])
}
# Input order, exact coverages and coefficients of the nonnegative fit.
support <- read67("atac_window_eligibility.tsv")
y <- read67("coverage.tsv",atac)
checks$coverage <- compare_sheet(support[names(y)],y,"NNLS eligibility",key=c("chrom","mb"),atol=0,rtol=0)
design <- readRDS(file.path(current67,"atac_design.rds"))
y <- read67("matrix.tsv",atac)
included <- subset(support,eligible,select=c(chrom,mb))
stopifnot(identical(rownames(design$dose),paste(included$chrom,included$mb,sep=":")))
checks$design <- compare_sheet(data.frame(included,design$dose),y,"NNLS design",atol=0,rtol=0)
checks$fitted <- compare_sheet(as.data.frame(design$predicted),read67("predictions.tsv",atac),
                               "NNLS fitted values",atol=1e-9,rtol=1e-9)
weights <- read67("atac_weights.tsv")
y <- read67("nnls_weights.tsv",replay)
checks$weights <- compare_sheet(weights[names(y)],y,"all NNLS weights",key=c("target","candidate"),atol=1e-9,rtol=1e-9)
stopifnot(all((weights$weight>=.1)==(y$weight>=.1)))
# The same genome-wide depth sums evaluated by R and Python. The
# original ratios were calculated *before* four-digit rounding.
x <- read67("atac_mixture_windows.tsv.gz")
y <- read67("atac_windows.tsv.gz",atac)
checks$mixture <- compare_sheet(x[names(y)],y,"conditional k6 fractions",key=c("lib","chrom","mb"))
before <- read67("atac_mixture_windows.tsv.gz",review67)
checks$terms <- compare_sheet(x[setdiff(names(before),"r")],before[setdiff(names(before),"r")],
  "original capped sums",key=c("lib","chrom","mb"),atol=0,rtol=0)
stopifnot(identical(x$lib,before$lib),identical(x$mb,before$mb),identical(x$chrom,before$chrom))
d <- data.frame(x[c("lib","chrom","mb","nn","r")],historical=before$r,delta=x$r-before$r,
  display_changed=as.numeric(sprintf("%.4g",x$r))!=before$r)
write_precise(subset(d,display_changed),"verification/rna/67n_mixture_rounding.tsv.gz")
print(d[which.max(abs(d$delta)),])
cat(sum(d$display_changed),"rounded ratio differences\n")
histogram <- read67("atac_mixture_summary.tsv")
y <- read67("atac_summary.tsv",atac)
checks$class <- compare_sheet(histogram[names(y)],y,"histogram raw")
checks$released <- release67("atac_mixture_summary.tsv",histogram[names(y)],review67)
# Peak-stratum counts can be checked in aggregate using separate
# pooled sums and the surviving split of window 49.
s <- read67("atac_strata_counts.tsv")
a <- aggregate(cbind(alt,reads)~lib,s,sum)
names(a)[2:3] <- c("nalt","n")
checks$strata <- compare_sheet(a,read67("atac_region_totals.tsv"),"pooled ATAC outside insertion",
                               key="lib",atol=0,rtol=0)
library <- read67("atac_plot_library.tsv")
checks$plot <- compare_sheet(library[names(histogram)],histogram,"figure genetic panel",key="lib")
p <- read67("atac_loo_positions.tsv")
checks$position <- compare_sheet(library[names(p)],p,"figure chromatin panel",key="lib")
checks$peak <- compare_sheet(read67("atac_plot_strata.tsv")[names(s)],s,"figure strata",key=c("lib","stratum"))
stopifnot(sum(subset(read67("atac_position_rank.tsv"),control)$below_mut1)==6L)
write_checks(do.call(rbind,checks),"verification/rna/67n.tsv")
