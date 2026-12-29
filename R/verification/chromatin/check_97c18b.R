source("verification/chromatin/discussion/check_display.R")

source("shared/formats.R")
root <- "../investigations/contacts/results"
prior <- function(name) read_source(file.path(root,paste0("k36_",name,".tsv")))
plans <- fresh("k36_support")
a <- fresh("k36_matched")
b <- prior("balance_support")[mark=="pooled" & balance %in% plans$balance]
key <- c("n_quantiles","mark","balance")
# As for 34x, 1e-8 allows for propagation in the constrained
# fit. 5e-10 relative covers the ten-digit text export.
compare_tables("97c18b_support",plans[,names(b),with=FALSE],b,key,
     setdiff(names(b),c(key,"status")),atol=1e-8,rtol=5e-10)
earlier <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/k36_balance.parquet"))
q <- as.data.table(readRDS("34_regional/tables/k36_balance_weights.rds"))
use <- function(d) d[mark=="pooled" & balance %in% plans$balance & weight>0,
     .(n_quantiles,mark,balance,chrom,start,arm,weight)]
compare_tables("97c18b_weight",use(q),use(earlier),c(key,"chrom","start"),"weight",atol=1e-10)
r <- prior("balance_effects")[mark=="pooled" & balance %in% plans$balance & outcome %in% a$outcome,
    .(n_quantiles,balance,outcome,HH,HL,LH,LL,difference=interaction,chrom_low,chrom_high)]
compare_tables("97c18b_effects",a[balance!="unweighted",names(r),with=FALSE],r,
    c("n_quantiles","balance","outcome"),c("HH","HL","LH","LL","difference","chrom_low","chrom_high"),
    atol=1e-8,rtol=5e-10,thresholds=list(difference=0,chrom_low=0,chrom_high=0))
z <- prior("unadjusted")[outcome %in% a$outcome,
     .(n_quantiles,outcome,difference=value,chrom_low=low,chrom_high=high,draws=n_boot)]
compare_tables("97c18b_unweighted",a[balance=="unweighted",names(z),with=FALSE],z,c("n_quantiles","outcome"),
     c("difference","chrom_low","chrom_high"),atol=1e-11,rtol=5e-10,thresholds=list(difference=0,chrom_low=0,chrom_high=0))
stopifnot(grepl("approached zero",passage("K50"),fixed=TRUE))
print(a[outcome=="all_CAC_diff",.(n_quantiles,balance,difference,chrom_low,chrom_high)])
print(plans[balance=="extended",.(n_quantiles,status,minimum_effective,maximum_effective)])
cat("K50 records an interpretation with no specific zero threshold. The extended fifths failed; thirds estimate a different population.\n")

