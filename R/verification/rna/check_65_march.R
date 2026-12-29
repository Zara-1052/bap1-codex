# Rscript verification/rna/check_65_march.R (mariner_env).
# Recalculate the two March QMD formulas from the original wide CSV.
# The optional table is conditional. No copy of it was retained.
source("verification/rna/overlap_checks.R")
folder <- file.path(dirname(overlap),"history")
run <- file.path(run_folder,"260304_randomizeregions")
data <- read.csv(file.path(run,"epi_randomizeregions_multi.csv"),row.names=1)
lines <- readLines(file.path(run,"assoc_analysis_randomizeregions.qmd"),warn=FALSE)
stopifnot(!any(grepl("^col_features *<-",trimws(lines))))
# Evaluate only the read-only, named matrix function and optional
# arithmetic block already inspected. Reject file operations.
paragraph <- function(first,last) {
  a <- grep(first,lines)[1L]
  b <- grep(last,lines)[1L]
  text <- lines[a:(b-1L)]
  stopifnot(a>0,b>a,!any(grepl("write|system|unlink|save|setwd|source[(]",text)))
  parse(text=text)
}
features <- c("ATAC","K27ac","K119ub","K27me3")
row_features <- col_features <- paste(rep(features,each=2),"fullpeak",rep(c("up","down"),4),sep="_")
i <- grep("^create_matrix <-",lines)
j <- which(seq_along(lines)>i & lines=="```")[1L]
fn <- lines[i:(j-1L)]
stopifnot(!any(grepl("write|system|unlink|save|setwd|source[(]",fn)))
eval(parse(text=fn))
oe <- create_matrix(data,row_features,col_features,"log2_OE")
sig <- create_matrix(data,row_features,col_features,"p_adj")
eval(paragraph("^results_table <-","^# Export results"))
d <- read_o("march_matrix.tsv",folder)
check(data.frame(row=d$row,column=d$column,oe=d$log2_oe,log_q=d$negative_log10_q),
     data.frame(row=rep(row_features,each=8),column=rep(col_features,8),
                oe=as.vector(t(oe)),log_q=as.vector(t(sig))),"QMD named matrix")
old <- read_o("march_optional.tsv",folder)
new <- read_o("march_named.tsv",folder)
convert <- function(x) data.frame(Row_Feature=x$row,Column_Feature=x$column,Observed=x$observed,
    Expected=round(x$expected,2),log2_OE=round(x$log2_oe,3),P_adjusted=x$q,
    Neg_log10_Padj=round(x$negative_log10_q,2),Direction=x$direction,
    Significant=ifelse(x$significant,"Yes","No"))
check(convert(old),results_table,"retained optional code")
# The scientific correction changes only the position lookup.
blocks <- paragraph("^results_table <-","^# Export results")
start <- grep("^results_table <-",lines)
end <- grep("^# Export results",lines)[1L]
code <- lines[start:(end-1L)]
stopifnot(sum(grepl("row_idx <- i",code,fixed=TRUE))==1L)
eval(parse(text=sub("row_idx <- i","row_idx <- match(row_feat,data[[paste0(col_feat,'.name')]])",code,fixed=TRUE)))
check(convert(new),results_table,"corrected export")
# Printed cells transcribed from the surviving March fullpeak PNG.
visible <- matrix(c(
  8.71,-10,4.56,.54,3.54,3,1.04,3.97,
  -10,9.88,-1.78,5.89,3.94,1.90,2.62,-3.61,
  4.56,-1.78,6.58,-10,.44,2.76,-10,1.40,
  .54,5.89,-10,6.23,3.81,-1.14,1.47,-10,
  3.54,3.94,.44,3.80,4.78,-10,3.65,1.08,
  3,1.89,2.77,-1.14,-10,6.17,.04,3.65,
  1.04,2.62,-10,1.47,3.65,.03,7.66,-10,
  3.98,-3.61,1.41,-10,1.08,3.65,-10,6.54),nrow=8,byrow=TRUE)
check(data.frame(value=d$text),data.frame(value=as.vector(t(visible))),"printed March circle labels")
save_checks("march")
