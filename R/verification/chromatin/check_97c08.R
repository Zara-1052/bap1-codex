source("verification/chromatin/discussion/check_display.R")

src <- "../reviews/opus_audit/norm_compare/results"
old <- function(id) read_source(file.path(src,paste0(id,".tsv")))
s <- fresh("esc_score")[version=="as_reported",.(mark,method,unit,S,S_true=calibrated)]
b <- rbindlist(list(old("esc_benchmark"),old("esc_null_control_k36")),fill=TRUE)
# Preserve 24np's allowance of 5e-12 log2 for a different order of
# summation and rounding in external library scales. Missingness is exact.
compare_tables("97c08_scores",s,b[method!="a_true",names(s),with=FALSE],c("mark","method","unit"),
               c("S","S_true"),atol=5e-12,thresholds=list(S=0))
w <- fresh("esc_extra_widths")[version=="as_reported",.(mark,unit,bin,S,all_pass)]
r <- old("csif_binsize_offsets")[system=="esc",.(mark,unit,bin,S,all_pass=as.logical(all_pass))]
compare_tables("97c08_width",w,r,c("mark","unit","bin"),"S",atol=5e-12,thresholds=list(S=0))
p <- fresh("esc_ratios")
p99 <- fresh("esc_libraries")[,.(name,p99_cov,kept_bins)]
old_p99 <- rbindlist(list(old("lab_percentile"),old("lab_percentile_k36")),fill=TRUE)
compare_tables("97c08_ties",p99,old_p99[system=="esc",names(p99),with=FALSE],"name")
e <- p[,.(mark,unit,S=percentile,S_true=calibrated)]
compare_tables("97c08_pair",e,b[method=="M2b_lab_rule_fragments",names(e),with=FALSE],
               c("mark","unit"),c("S","S_true"),atol=1e-13)
m <- fresh("esc_methods")
mark_id <- "H2AK119ub"
a <- old("genotype_offsets_summary")[system=="adult" & mark==mark_id]
stopifnot(setequal(m[adult==TRUE,method],a$method),
          setequal(m[esc==TRUE,method],s[mark==mark_id,method]))
print(m[, .N,by=.(adult,esc)])
x <- p[mark==mark_id]
stopifnot(all(x$same_percentile),max(abs(x$percentile-x$depth_difference))<1e-13,
          all(fresh("esc_libraries")[mark==mark_id,p99_cov]==3))
tall <- fresh("esc_score")[mark==mark_id]
width <- fresh("esc_extra_widths")[mark==mark_id]
stopifnot(all(tall$S<tall$calibrated),all(width$S<width$calibrated))
f <- "esc_ratios.tsv"
comment <- "Lab fragment p99=3 for all four samples. This recovers only a library size contrast, reported divided by the calibrated log2 rise."
rows <- list(
 claim("N251","method families","nine",uniqueN(m[adult==TRUE,family]),-1,"esc_methods.tsv","families",target=9),
 claim("N251","adult H2AK119ub variants","22",sum(m$adult),-1,"esc_methods.tsv","variants",
       "The 24 ESC rows per pair share 15 method IDs with adult. All nine families occur in both."),
 claim("N253","pairs","two",nrow(x),-1,f,"pairs",target=2),
 claim("N253","calibration pair 1","+1.43",x[unit=="pair1",calibrated],2,f),
 claim("N253","calibration pair 2","+1.72",x[unit=="pair2",calibrated],2,f),
 claim("N253","H2AK119ub methods reaching calibration","None",sum(tall$S>=tall$calibrated),-1,
       "esc_score.tsv","methods","Includes the revised eligibility check. Extra widths also fall short.",target=0),
 claim("N255","lab rule pair 1","4%",x[unit=="pair1",percent_log2],0,f,"percent",comment),
 claim("N255","lab rule pair 2","4%",x[unit=="pair2",percent_log2],0,f,"percent",comment))
save_checks("97c08",do.call(rbind,rows))
opus <- readLines("../OPUS_REPORT.md",warn=FALSE)
stopifnot(all(grepl("4%",opus[c(45,238)],fixed=TRUE)))
cat("OPUS 45 and 238 share this 4% result.\n")

