# Rscript verification/chromatin/check_25archives.R
# Recheck exact paired archives and hashes using immutable receipts.
# 20b already compared every endpoint. Here test the RING1B keys also
# on the two originally supplied copies, including their distinct MAPQs.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
opus <- file.path(work,"retained/opus")
audit <- "../reviews/opus_audit/fix_rerun"
ref <- file.path(audit,"verify/results")
out <- "verification/chromatin"
registry <- fread("25_assays/tables/library_key.tsv")[mark=="ring1b"]
# Avoid combining chromosome and position into a floating-point key.
keys <- function(path) {
  d <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  rows <- nrow(d)
  q <- d[mapq>=30L,.(ch,left,span)]
  setorder(q,ch,left,span)
  keep <- c(TRUE,diff(q$ch)!=0L | diff(q$left)!=0L | diff(q$span)!=0L)
  list(rows=rows,high=nrow(q),key=q[keep])
}
compared <- list()
for (i in seq_len(nrow(registry))) {
  r <- registry[i]
  a <- keys(file.path(work,"retained/polycomb/bam_fragments",paste0(r$library,".parquet")))
  b <- keys(file.path(opus,"fragments",paste0(r$name,".parquet")))
  same <- nrow(a$key)==nrow(b$key) && all(vapply(names(a$key),function(k)
    all(a$key[[k]]==b$key[[k]]),TRUE))
  compared[[i]] <- data.table(polycomb=r$library,opus=r$name,rows_polycomb=a$rows,rows_opus=b$rows,
           q30_polycomb_pairmin=a$high,q30_opus_read1=b$high,uniq_q30_polycomb=nrow(a$key),
           uniq_q30_opus=nrow(b$key),uniq_keys_identical=same)
  cat(format(Sys.time()),r$library,nrow(a$key),"unique endpoint keys identical",same,"\n")
  rm(a,b)
  gc()
}
compare_tables("25_converter_keys",rbindlist(compared),file.path(ref,"check1b_polycomb_keys.tsv"),"polycomb")

# Historical modification times are stored separately. They identify
# source copies but need not survive a file transfer.
jobs <- fread(file.path(audit,"results/jobs_all.txt"),header=FALSE,col.names=c("bam","file"))
lines <- readLines("../investigations/temporal_order/logs/superseded/bam_fragments.log.halfpair")
logged <- fread(text=paste(lines[grepl("[.]bam [0-9]+$",lines)],collapse="\n"),header=FALSE,
                col.names=c("bam","depth"))
early <- fread("../reviews/opus_audit/upstream/results/fragment_parity_libraries.tsv")
hashes <- function(name) {
  h <- fread(file.path(audit,"results",name),header=FALSE)
  setNames(h$V1,basename(h$V2))
}
ho <- hashes("md5_halfpair_superseded_fragments.txt")
hn <- hashes("md5_fullpair_fragments.txt")
parquet <- reticulate::import("pyarrow.parquet",convert=FALSE)
nrows <- function(path) as.numeric(reticulate::py_to_r(parquet$read_metadata(path)$num_rows))
old <- file.path(opus,"fragments_halfpair_superseded",jobs$file)
new <- file.path(opus,"fragments",jobs$file)
records <- data.table(library=sub(".parquet$","",jobs$file),old_rows=vapply(old,nrows,0),new_rows=vapply(new,nrows,0),
           logged_halfpair_rows=logged$depth[match(jobs$bam,logged$bam)],
           old_mtime=format(file.mtime(old),"%H:%M:%S",tz="UTC"),
           new_mtime=format(file.mtime(new),"%H:%M:%S",tz="UTC"),
           old_md5_ok=tools::md5sum(old)==ho[jobs$file],new_md5_ok=tools::md5sum(new)==hn[jobs$file])
records[,upstream_n_opus:=early$n_opus[match(library,early$name)]]
records[,old_rows_eq_logged:=old_rows==logged_halfpair_rows]
records[,old_rows_eq_upstream:=is.na(upstream_n_opus) | upstream_n_opus==old_rows]
records[,new_over_old:=new_rows/old_rows]
fwrite(records,file.path(out,"25_parquet_inventory.tsv"),sep="\t")
expected <- fread(file.path(ref,"check4_parquets.tsv"),na.strings=c("NA",""),colClasses=list(character=c("old_mtime","new_mtime")))
compare_tables("25_immutable_parquets",records[,!c("old_mtime","new_mtime")],
   expected[,!c("old_mtime","new_mtime")],"library","new_over_old",1e-14)
cat("Changed timestamps",sum(records$old_mtime!=expected$old_mtime),sum(records$new_mtime!=expected$new_mtime),"\n")
