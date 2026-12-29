# Rscript verification/external/check_58mnop.R
source("verification/external/strand_sensitivity.R")
checks <- list()
# Cross products amplify floating point error. Use the earlier
# 1e-7 determinant check for products in square to fourth powers
# of points. Training ratios and projections are checked separately.
key <- c("group","background","method")
checks$training <- sensitivity_test("scale_training","timing",c("background","method","screen","chrom"))
checks$tests <- sensitivity_test("scale_tests","timing",c(key,"screen","sex"),1e-7)
checks$scale <- sensitivity_test("scale","timing",c(key,"stat"),1e-7)
folds <- readRDS(file.path(evoc_tables,"scale_folds.rds"))
original <- read_npz(file.path(raw,"timing/multipliers.npz"))
stopifnot(setequal(names(folds$scales),names(original)))
for (k in names(original)) checks[[k]] <- compare_tables(data.frame(s=c(folds$scales[[k]])),
   data.frame(s=c(original[[k]])),k,numeric_fields="s",atol=1e-10)
key <- c("group","method","depth","mode")
checks$local <- sensitivity_test("timing_site","timing",key,1e-7)
checks$individual <- sensitivity_test("timing_site_support","timing",c(key,"sex","screen"),1e-7)
# The unscaled T residual is also the first two-state determinant.
a <- read_tsv(file.path(evoc_tables,"scale.tsv"))
b <- read_tsv(file.path(evoc_tables,"line.tsv.gz"))
a <- subset(a,background=="other" & method=="original" & stat=="residual_T" & group %in% evoc_groups)
b <- subset(b,orientation=="strong" & depth==1 & ordering=="same" & spec=="adult" &
           x=="T_mean" & y=="T_gap" & stat=="det" & group %in% evoc_groups)
fields <- c("group","value","lo","hi")
checks$cross <- compare_tables(a[fields],b[fields],"same residual","group",fields[-1],1e-7)
# Independent raw archive reader. Compare the estimates directly
# and the cross-implementation gaps separately at source precision.
a <- read_tsv(file.path(evoc_tables,"timing_check.tsv"))
b <- read_tsv(file.path(review,"timing_check.tsv"))
direct <- read_tsv(file.path(evoc_tables,"timing_site_support.tsv"))
d <- subset(direct,group=="gain" & method=="all" & depth==2)
i <- match(paste(10*a$i+a$j,a$sex,a$mode),paste(d$screen,d$sex,d$mode))
stopifnot(all(a$n==d$n[i]),max(abs(a$estimate-d$delta[i]))<1e-7)
a$difference <- a$estimate-d$delta[i]
checks$independent <- compare_tables(a,b,"two independent decoders",c("i","j","sex","mode"),
                                   c("estimate","difference"),1e-7)
panel <- paired_strands()
choices <- readRDS(file.path(evoc_tables,"timing_selection.rds"))
for (id in names(choices)) {
   selection <- screen_sites(panel$panel,substr(id,1,2))$gain
   stopifnot(identical(choices[[id]],which(selection & panel$common>=2 & apply(panel$em_depth,1,min)>=1)))
}
save_comparison(do.call(rbind,checks),"verification/external/58mnop.tsv")
