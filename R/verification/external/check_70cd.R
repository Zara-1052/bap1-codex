# Rscript verification/external/check_70cd.R
# Exact parsed text values under the alternative decimal calculation
# and all 37 released summary strings at their recorded precision.
source("verification/core/compare.R")
source("shared/precision.R")
old <- "../investigations/tet_reference/historical"
repo <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
           "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
hist <- "70_purkinje/historical"
name <- "demethylation_ratio_all_genes.tsv"
checks <- list()
checks$genes <- compare_tables(read.delim(file.path(hist,"binary64",name)),
      read.delim(file.path(repo,name)),"lab inputs")
ref <- read.delim(file.path(old,"tet_ko_comparison_matched_genes.tsv"))
checks$all <- compare_tables(read.delim(file.path(hist,"binary64/matched_genes.tsv")),ref,"joined genes")
# Keep the signed values attached to their original study and statistic.
fixed <- function(x,digits) sprintf("%.*f",digits,x)
p_text <- function(x) ifelse(x<2.2e-16,"p < 2.2e-16",sprintf("p = %.2e",x))
comparison <- list()
for (version in c("connected","archived_input","binary64")) {
  now <- read.delim(file.path(hist,version,"matched_genes.tsv"))
  stopifnot(identical(now$gene,ref$gene),identical(now$chromatin_state,ref$chromatin_state))
  numeric <- grep("ratio|relative",names(now),value=TRUE)
  for (k in numeric) {
    a <- now[[k]]
    b <- ref[[k]]
    comparison[[paste(version,k)]] <- data.frame(version,field=k,rows=length(a),changed=sum(a!=b),
         sign=sum(sign(a)!=sign(b)),rank=sum(rank(a)!=rank(b)),largest=max(abs(a-b)))
  }
  estimates <- readRDS(file.path(hist,version,"estimates.rds"))$fit$summary
  stopifnot(length(estimates)==37L)
  text <- fixed(estimates,4L)
  text[1] <- as.character(estimates[1])
  text[c(2,3,5,6)] <- fixed(estimates[c(2,3,5,6)],6L)
  percent <- c(10:13,24:29,35)
  text[percent] <- fixed(estimates[percent],1L)
  p <- c(17,19,21,31,37)
  text[p] <- p_text(estimates[p])
  target <- read.delim(file.path(old,"tet_ko_comparison_summary.tsv"),quote="")
  check <- data.frame(metric=names(estimates),original_label=target$metric,actual=text,expected=target$value)
  write_precise(check,paste0("verification/external/70d_",version,".tsv"))
  checks[[version]] <- compare_tables(data.frame(value=text),target["value"],version)
}
numbers <- do.call(rbind,comparison)
write_precise(numbers,"verification/external/70d_numerical.tsv")
print(numbers)
save_comparison(do.call(rbind,checks),"verification/external/70cd.tsv")
stopifnot(!any(numbers$sign),!any(numbers$rank))
