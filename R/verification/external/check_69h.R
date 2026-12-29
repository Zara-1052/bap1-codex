# Rscript verification/external/check_69h.R
# Discrete counts and masks must be exact. The deposited 'estimate'
# column is a shortest-decimal float32, checked in that storage type.
# Allow 2e-12 for double-precision correlation and means over up to
# three million strands (centering and covariance reduction order).
source("verification/core/compare.R")
source("69_strand_index/whole_library.R")
base <- "69_strand_index/whole"
ref <- "../investigations/tet_reference/results"
fetch <- function(filename) read_tsv(file.path(base,filename))
combined <- function(name) do.call(rbind,lapply(pc_runs,function(run)
  read_tsv(file.path(ref,paste0(run,"_",name,".tsv")))))
test <- list()
test$support <- compare_tables(fetch("full_support.tsv"),file.path(ref,"full_support.tsv"),
             "alignment and endpoint support",c("run","mate"),"redundancy",3e-16)
test$piles <- compare_tables(fetch("pileups.tsv.gz"),file.path(ref,"pileups.tsv.gz"),
                   "masked pileups",c("run","chrom","start","strand","mode"))
test$counts <- compare_tables(fetch("counts.tsv"),combined("counts"),"count matrices",c("run","chrom","mode"))
test$grid <- compare_tables(fetch("grid.tsv"),combined("grid"),"grid identity",c("run","chrom"))
checks <- combined("check")
checks$estimate <- float32(checks$estimate)
candidate <- fetch("check.tsv")
candidate$estimate <- float32(candidate$estimate)
test$strand <- compare_tables(candidate[names(checks)],checks,"strand assignments",
           c("run","chrom","mate","reference","channel"),
           c("same_mad","opp_mad","raw_mean","same_r","opp_r"),2e-12)
wide <- subset(fetch("storage.tsv"),!initial_ok)
print(wide)
stopifnot(nrow(wide)==1L,wide$run=="SRR13665297",wide$chrom=="chr2",
          wide$mode=="r1_allpaired",wide$highest==86953,wide$storage_bits==32)
logs <- file.path(dirname(ref),"logs")
print(tail(readLines(file.path(logs,"pack_297.log")),10))
reported <- do.call(rbind,lapply(pc_runs,function(run) {
  suffix <- substr(run,9,11)
  extra <- if (suffix %in% c("292","297","298")) "_wide" else ""
  path <- file.path(logs,paste0("pack_",suffix,extra,".log"))
  line <- grep("^fragment sizes",readLines(path),value=TRUE)
  stopifnot(length(line)==1L)
  sizes <- as.integer(strsplit(trimws(gsub("[^ 0-9]","",line))," +")[[1]])
  data.frame(run,percent=c(1,10,25,50,75,90,99),length=sizes)
}))
test$lengths <- compare_tables(fetch("length_quantiles.tsv"),reported,"insert percentiles",c("run","percent"))
save_comparison(do.call(rbind,test),"verification/external/69h.tsv")
