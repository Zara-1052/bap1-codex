# Rscript verification/chromatin/check_connected_arms.R from research/R.
# Use all regenerated anchors to redo every site, window and QC request.
# Continuous measurements are not re-used until every boundary and every
# exclusion has matched the separately generated arm measurement table.
source("shared/formats.R")
source("shared/intervals.R")
source("21_variant/arm_measurements.R")
library(data.table)
setDTthreads(1L)
dir <- Sys.getenv("BAP1_ARM_DIR")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
blacklist <- rbindlist(lapply(file.path(repos,"mariner_hi-c",
                  c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed")),
                   fread,header=FALSE,select=1:3,col.names=c("chrom","start","end")))
centers <- fread("verification/chromatin/21b_rebuilt_centers.tsv.gz")
mm10 <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
details <- list()
for (chr in paste0("chr",1:19)) {
  request <- make_arms(centers[chrom==chr],mm10[V1==chr,V2],blacklist[chrom==chr])
  original <- read_parquet(file.path(dir,paste0(chr,".parquet")),names(request$arms))
  omitted <- fread(file.path("21_variant/tables/arms",paste0(chr,"_excluded.tsv.gz")))
  compare <- function(x,y,kind) {
    stopifnot(nrow(x)==nrow(y),setequal(names(x),names(y)))
    delta <- vapply(names(x),function(field)sum(x[[field]]!=y[[field]]),numeric(1))
    if (any(delta>0)) stop(chr," changed window boundary or flag in ",kind)
    data.table(chrom=chr,kind,field=names(delta),n=nrow(x),different=delta)
  }
  details[[chr]] <- rbind(compare(request$arms,original,"included"),
                          compare(request$excluded,omitted,"excluded"))
  cat(chr,nrow(original),"included windows and",nrow(omitted),"excluded centers exact\n")
}
checks <- rbindlist(details)
fwrite(checks,"verification/chromatin/21b_connected_windows.tsv",sep="\t")
