# Exact domain keys, signs, membership and original output formats.
# The first comparison printed 5 significant digits and the two grids
# use 4 significant digits and 5 decimal places. The directly integrated
# source table stored each sum at 6 decimal places. The 60 sampled regions
# must also agree in the original order.
library(data.table)
source("verification/chromatin/compare_printed.R")
source("shared/decimal_input.R")
source("shared/precision.R")
out <- "24_consumers/tables"
origin <- "../reviews/opus_audit/offset_consumers"
ref <- file.path(origin,"results")
proof <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
read_result <- function(folder,name,chars=character()) {
  table <- fread(file.path(folder,name),na.strings=c("NA",""),integer64="double",
                 colClasses=if (length(chars)) list(character=chars) else NULL)
  for (k in names(table)[vapply(table,is.character,TRUE)])
    set(table,i=which(table[[k]]==""),j=k,value=NA_character_)
  table
}

name <- "q2_hic_tad.tsv"
compare_printed("24ag_domains",read_result(out,name),read_result(ref,name),
          c("mark","scope","scale","comparison"),"%.5g",
          c("offset","pearson_r","pearson_p","spearman_rho","spearman_p","median_log2_ratio"))
name <- "q2_sensitivity.tsv"
compare_printed("24ag_small_grid",read_result(out,name),read_result(ref,name),c("scope","offset_removed"),
                "%.4g",c("pearson","spearman"))
name <- "v3_q2_hic.tsv"
x <- read_result(out,name)
x[,factor_removed:=round(factor_removed,5)]
compare_printed("24ag_grid",x,read_result(proof,name),c("scope","factor_removed"),
                "%.5f",c("pearson","spearman","frac_gain"))
x <- read_result(out,"v3_q2_spotcheck.tsv")
y <- read_result(proof,"v3_q2_spotcheck.tsv")
stopifnot(identical(x$TAD,y$TAD))
compare_printed("24ah_spots",x,y,"TAD","%.6g")
x <- read_result(out,"domain_recount.tsv.gz")
paper <- "/data2/rs_256/hic/cool/paper"
y <- fread(file.path(paper,"reference/tads/TAD_signal_modifications.tsv"),select=names(x))
y <- y[TAD_name %in% x$TAD_name]
compare_printed("24ah_all",x,y,c("TAD_name","seqnames","start","end"),"%.6f")
# Confirm that the two named reference tracks are also the two exact
# plotting tracks. Compare bytes directly as in the independent check.
copies <- fread("24_offsets/tables/md5_copies.tsv")
refs <- "/data2/rs_256/hic/ref_bigwigs"
sdsc <- "/data2/codex/repos/sdsc/bigwigs"
plots <- "/data/rs_256/genomewide_plots"
for (cond in c("Ctrl","Mut")) {
  name <- paste0("H2AK119ub",cond,".bw")
  source <- file.path(plots,paste0("H2AK119ub",cond,if (cond=="Ctrl") "4.bw" else "2.bw"))
  stopifnot(system2("cmp",shQuote(c(file.path(refs,name),source)))==0L,
            system2("cmp",shQuote(c(file.path(refs,name),file.path(sdsc,name))))==0L,
            copies[path==source & copy_path==file.path(refs,name),all(identical)])
  print(read_result(out,"v1_totals.tsv")[path==source,.(track,public_name,date,autosomal_total)])
}
cat("Reference tracks, native sums and changes at all TADs verified\n")

