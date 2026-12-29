source("verification/chromatin/discussion/check_display.R")

old <- function(name) read_source(file.path("../reviews/opus_audit/me3_matching/results",paste0(name,".tsv")))
a <- fresh("matching_pairs")[version=="reported"]
y <- old("matched_excess")[contrast=="active:up-vs-none" & method=="cem3"]
fields <- intersect(names(a),names(y))
compare_printed("97c11_matched",a[,..fields],y[,..fields],c("date","pair"),"%.5g",
     exact=c("n_treated","n_comp"))
z <- fresh("matching_converse")[version=="reported",!"version"]
v <- old("converse_balance")[group=="all_active",names(z),with=FALSE]
# Same bounds as 23. Five significant digits in the source allow
# 5e-5 relative, and the finite difference optimizer adds 2e-7 absolute.
compare_tables("97c11_converse",z,v,"pair",setdiff(names(z),c("pair","n_treated","n_comp")),
    atol=2e-7,rtol=5e-5,thresholds=list(excess_adj=0))
slopes <- fresh("matching_slopes")[version=="reported",!"version"]
model <- old("glm_coefficients")[model=="c_ubchange+acchange+cov" & term %in% c("ac_change","ub_change")]
compare_tables("97c11_joint",slopes,model,c("pair","model","term"),
    c("coef_log2_per_sd","coef_log2_per_unit","sd","se_log2_per_sd"),
    atol=2e-7,rtol=5e-5,thresholds=list(coef_log2_per_sd=0,coef_log2_per_unit=0))
m <- fresh("matching_summary")
x <- m[version=="reported"]
stopifnot(all(z$excess_adj>0),all(slopes[term=="ac_change",coef_log2_per_unit]<0),
          all(slopes[term=="ub_change",coef_log2_per_unit]>0))
print(m)
label <- old("summary")[spec %in% paste("active:up-vs-none",c("raw","cem3"))]
stopifnot(all(label[spec=="active:up-vs-none raw",mean]==round(x$before,3)),
          all(label[spec=="active:up-vs-none cem3",mean]==round(x$after,3)),
          all(label$n_positive==4))
p <- "matching_summary.tsv"
records <- list(
 claim("S3","before extra","+0.659",x$before,3,p),
 claim("S3","before gain territory","100%",x$raw_area_percent,-1,p,"percent"),
 claim("S3","before positive","4 of 4",x$before_positive,-1,p,"pairs",target=4),
 claim("S3","after extra","+0.358",x$after,3,p),
 claim("S3","after gain territory","80%",x$matched_area_percent,0,p,"percent"),
 claim("S3","after positive","4 of 4",x$after_positive,-1,p,"pairs",target=4),
 claim("S3n2","numbered comparisons","Four",x$pairs,-1,p,"pairs",target=4),
 claim("S3n2","collection dates","three",x$dates,-1,p,"dates",target=3),
 claim("S3n3","gain share change","+1.135",x$gain,3,p,
       explanation="With inclusive workbook starts, 1.135500333 rounds to 1.136."),
 claim("S3n3","outside share change","+0.477",x$outside,3,p),
 claim("S3n3","area retained","80%",x$matched_area_percent,0,p,"percent"),
 claim("S3n4","positive compared with uncalled","four",x$after_positive,-1,p,"pairs",target=4))
save_checks("97c11",do.call(rbind,records))

