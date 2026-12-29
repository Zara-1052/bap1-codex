# Rscript verification/chromatin/check_25v2.R
# The inline command was reported retroactively without its output.
# Check rerun definitions against the recorded sources and the closest
# surviving receipts. The exact historical probe is unavailable.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
out <- "25_assays/tables/revisions"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
prior <- "../reviews/opus_audit/fix_rerun/verify"
lines <- readLines(file.path(prior,"commands.log"))
stopifnot(grepl("pc1_bins NaN/peak-overlap check",lines[30],fixed=TRUE))
read <- function(name) fread(file.path(out,paste0(name,".tsv")))
x <- read("early_counts")[,.(rows=sum(templates),high=sum(q30)),by=version]
z <- fread(file.path(prior,"results/check1b_polycomb_keys.tsv"))[polycomb=="Ring1Bctrl4"]
totals <- data.table(version=c("polycomb","repaired"),rows=c(z$rows_polycomb,z$rows_opus),
          high=c(z$q30_polycomb_pairmin,z$q30_opus_read1))
compare_tables("25v2_counts",x,totals,"version")
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
columns <- read("early_columns")
for (id in c("polycomb","repaired")) {
  f <- if(id=="polycomb") "polycomb/bam_fragments/Ring1Bctrl4.parquet" else "opus/fragments/RING1B_260430_9_ctrl.parquet"
  meta <- pq$ParquetFile(file.path(work,f))
  fields <- unlist(reticulate::py_to_r(meta$schema_arrow$names),use.names=FALSE)
  stopifnot(identical(fields,columns[version==id][order(column),name]),
      reticulate::py_to_r(meta$metadata$num_rows)==x[version==id,rows])
  meta$close()
}
# Compare all 25 kb records with the retained pre-repair source.
old <- as.data.table(read_parquet(file.path(work,"contacts/pc1_bins.parquet"),
                   c("chrom","start","end","clean","adult_ctrl")))
old <- old[chrom %in% paste0("chr",1:19)]
pc <- fread("22_ubiquitin/tables/pc_quintiles.tsv.gz")
compare_tables("25v2_pc1",pc[,names(old),with=FALSE],old,c("chrom","start","end"),"adult_ctrl",atol=1e-15)
current <- read("ac_overlap")
path <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),
          "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
peak <- fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))[chrom %in% paste0("chr",1:19)]
setorder(old,chrom,start)
# Independent disjoint-interval prefix lengths. Count bases to the
# left of each endpoint, omitting any gap after the preceding row.
tested <- rbindlist(lapply(unique(peak$chrom),function(chr) {
   h <- peak[chrom==chr][order(start)]
   p <- old[chrom==chr]
   stopifnot(all(head(p$end,-1)<=tail(p$start,-1)),all(head(h$end,-1)<=tail(h$start,-1)))
   preceding <- c(0,cumsum(p$end-p$start))
   area <- function(x) {
      j <- findInterval(x,p$start)
      preceding[1L+j]-ifelse(j==0,0,pmax(0,p$end[pmax(j,1L)]-x))
   }
   h[,covered_bp:=area(end)-area(start)]
   h[,missing_bp:=end-start-covered_bp]
   h[,pc_windows:=findInterval(end-1L,p$start)-findInterval(start,p$end)]
   h[,overlap_other_ac:=0L]
   h
}))
compare_tables("25v2_overlaps",current,tested,c("chrom","start","end"))
print(current[,.(n=.N,missing=sum(missing_bp)),by=.(absent=pc_windows==0L,complete=missing_bp==0L)])
cat("Control fragment columns, counts and full interval overlaps agree.\n")
