# Rscript verification/chromatin/check_29pm05b.R
# First run verification/chromatin/replay_29pm05b.sh with a fresh directory.
source("verification/chromatin/compare_tables.R")
proof <- file.path("verification/chromatin",Sys.getenv("BAP1_PARMAR_JOIN","validation_run1"))
section <- "29_parmar_method/tables"
input <- function(file) fread(file.path(proof,file),na.strings=c("NA",""))
actual <- fread(file.path(section,"validation_cells.tsv"))
summary <- fread(file.path(section,"validation_summary.tsv"))
a <- input("out_sums.tsv.gz")
b <- input("fast.tsv.gz")
r <- input("relative.tsv")
tracks <- grep("^H2AK119ub",names(b),value=TRUE)
key <- c("chrom","start","end")
stopifnot(nrow(a)==4*nrow(b),length(tracks)==12L,nrow(b)==summary$matrix_regions)
for (chunk in 1:3) {
  i <- seq_len(nrow(b))
  j <- i+chunk*nrow(b)
  stopifnot(all(vapply(names(a),function(k) identical(a[[k]][i],a[[k]][j]),TRUE)))
}
reshape <- function(d,name,keys=key) melt(d,id.vars=keys,measure.vars=tracks,
   variable.name="track",value.name=name,variable.factor=FALSE)
m <- merge(reshape(head(a,nrow(b)),"matrix_sum"),reshape(b,"precise"),by=c(key,"track"))
m[,key:=paste0(chrom,":",start,"-",end)]
joined <- merge(m,reshape(r,"relative","key"),by=c("key","track"))
# Same 2,000-bin binary reduction and serialized text limits as 29pm05.
# Compare the relative discrepancy separately to 1e-12 absolute. Zero
# measurement denominators are checked exactly before using a floor.
fields <- c(key,"track","matrix_sum","precise")
compare_tables("29pm05b_signals",actual[,..fields],joined[,..fields],c(key,"track"),
      c("matrix_sum","precise"),atol=2e-10,rtol=1e-12,thresholds=list(matrix_sum=0,precise=0))
columns <- c(key,"track","relative")
compare_tables("29pm05b_relative",actual[,..columns],joined[,..columns],c(key,"track"),
      "relative",atol=1e-12)
prior <- readLines("../reviews/opus_audit/parmar_method/logs/validation_computematrix_vs_fast.log")
numbers <- grep("^max relative difference",prior,value=TRUE)
v <- strsplit(numbers," +")[[1]]
stopifnot(sprintf("regions computeMatrix %d fast %d matched %d",summary$matrix_regions,
         summary$fast_regions,summary$matched_regions) %in% prior,
         as.numeric(v[5])==nrow(joined),length(unique(joined$key))==summary$matched_regions)
reported <- as.numeric(v[c(7,10)])
actual <- c(summary$maximum,summary$median)
replayed <- c(max(joined$relative),median(joined$relative))
print(data.frame(reported,actual,replayed))
stopifnot(max(abs(actual-reported))<1e-12,max(abs(replayed-reported))<1e-12)

