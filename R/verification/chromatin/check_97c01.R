source("verification/chromatin/discussion/check_display.R")

# Compare unrounded estimates before considering how the note was written.
path <- "../investigations/ub_composition/lab_trace/results"
trace <- function(name) read_source(file.path(path,paste0(name,".tsv")))
x <- fresh("percentile_libraries")
q <- trace("quantiles")[type=="input"]
compare_tables("97c01_inputs",x[,.(lib,n_bins_kept,p99_input,frac_kept_zero)],
   q[,.(lib,n_bins_kept,p99_input=z99,frac_kept_zero)],"lib",
   c("p99_input","frac_kept_zero"),1e-13)
f <- trace("factors")
compare_tables("97c01_scale",x[,.(lib,date,genotype,multiplier,p99_plotted,
   median=round(chr19_median,4),readable)],f[,.(lib,date,genotype,multiplier=lab_rule_1_over_nf,
   p99_plotted=z99_rnorm_track,median=observed_rnorm_over_input,readable=rnorm_total_readable)],
   "lib",c("multiplier","p99_plotted","readable"),1e-13,1e-14)
obs <- fresh("date_offsets")
ratios <- trace("offset_summary")[date!="mean"]
compare_tables("97c01_observed",obs[,.(date,offset)],
    ratios[,.(date,offset=lab_offset_log2_total_rnorm)],"date","offset",1e-13)
tail <- fresh("percentile_tail")[peak_start=="as_read"]
source_tail <- trace("threshold_location")[selection=="top1pct" & type=="rnorm"]
compare_tables("97c01_ties",tail[,.(lib,n_bins,n_me3_only,n_ub_up)],
    source_tail[,.(lib,n_bins,n_me3_only,n_ub_up)],"lib")
p <- fresh("predicted_offsets")
stopifnot(abs(p[type=="frag_all",per_fragment]+mean(ratios$lab_rule_on_depth_all_log2_z99))<1e-13)
prior <- readLines("../reviews/opus_audit/parmar_method/verify/logs/rpkm_vs_rnorm_2025.log")
y <- x[plain_RPKM==TRUE]
for (i in seq_len(nrow(y))) {
  pair <- sprintf("'%s': %.4f",y$lib[i],y$measured_ratio[i])
  stopifnot(any(grepl(pair,prior,fixed=TRUE)))
}
may <- fresh("may_totals")[scope=="T_readable"]
for (i in seq_len(nrow(may))) {
  label <- sprintf("%s T_readable: log2 mean(mut)/mean(ctrl) (geometric) = %+.4f",
                   may$source[i],may$log2_ratio[i])
  stopifnot(label %in% prior)
}

# The printed multiplier column can be recovered from four-place
# measured ratios with an extra half-up rounding step. The applied
# rule itself is the ratio of the reference and input percentiles.
b <- "percentile_libraries.tsv"
v <- list()
for (i in 1:4) {
  id <- paste0("N",49+i)
  parts <- trimws(strsplit(passage(id),"|",fixed=TRUE)[[1]])
  lib <- parts[2]
  position <- which(y$lib==lib)
  z <- y[position]
  stopifnot(nrow(z)==1L)
  v <- c(v,list(
    claim(id,paste(lib,"input p99"),parts[3],z$p99_input,2,b,"height"),
    claim(id,paste(lib,"output p99"),parts[4],z$p99_plotted,2,b,"height"),
    claim(id,paste(lib,"multiplier in formula"),parts[5],z$multiplier,3,b,"factor",
          "The formula uses unrounded 99th percentiles. Ratios measured after output rounding differ."),
    claim(id,paste(lib,"ratio of measured totals"),parts[5],z$measured_ratio,3,b,"factor",
          "Direct rounding of measured totals. A second display step is tested separately."),
    claim(id,paste(lib,"four-place total ratio then half-up"),parts[5],z$measured_half_up,3,b,"factor",
          "Compatible display convention only. Original rounding order unknown.")))
}
a <- "may_totals.tsv"
d <- "date_offsets.tsv"
e <- "predicted_offsets.tsv"
records <- list(
  claim("N33","retained bin width","50",mean(x$width_bp),0,b,"bp"),
  claim("N63","May RPKM total","+2.5%",may[source=="rpkm_input",percent],1,a,"percent"),
  claim("N64","May percentile total","−12.9%",may[source=="percentile",percent],1,a,"percent",
        "Direct conversion rounds to −13.0%."),
  claim("N64","May after log rounding","−12.9%",may[source=="percentile",percent_after_rounding],
        1,a,"percent","Compatible with first rounding the log change to three places."),
  claim("N66","added by final normalization","−0.235",may[source=="percentile",added_log2],3,a),
  claim("N68","controls","six",sum(obs$n_ctrl),-1,d,"libraries",target=6),
  claim("N68","mutants","six",sum(obs$n_mut),-1,d,"libraries",target=6),
  claim("N68","mean across dates","−0.276",mean(obs$offset),3,d),
  claim("N68","loss over dates","17%",100*(1-2^mean(obs$offset)),0,d,"percent"),
  claim("N68","dates with a negative offset","four",sum(obs$offset<0),-1,d,"dates",target=4),
  claim("N79","earlier prediction magnitude","0.273",-p[type=="frag_all",per_fragment],3,e,
       explanation="Per fragment. The coverage-based comparison gives 0.239."),
  claim("N79","observed magnitude","0.276",-mean(obs$offset),3,d),
  claim("S20n2","bin size","50",mean(x$width_bp),0,b,"bp",
        "Nonzero means present in at least one library. Every individual track retained some zeros."))
for (i in seq_len(4)) {
  id <- paste0("N",71+i)
  token <- trimws(strsplit(passage(id),"|",fixed=TRUE)[[1]][3])
  records <- c(records,list(claim(id,obs$date[i],token,obs$offset[i],3,d)))
}
for (j in c(93,94)) {
  x <- if (j==93) "me3_percent" else "gain_percent"
  parts <- trimws(strsplit(passage(paste0("N",j)),"|",fixed=TRUE)[[1]])
  for (g in c("ctrl","mut")) {
    pair <- range(tail[genotype==g,get(x)])
    values <- strsplit(parts[if(g=="ctrl") 3 else 4],"–",fixed=TRUE)[[1]]
    for (i in 1:2) records <- c(records,list(claim(paste0("N",j),
       paste(g,x,c("minimum","maximum")[i]),values[i],pair[i],0,"percentile_tail.tsv","percent")))
  }
}
save_checks("97c01",do.call(rbind,c(v,records)))
