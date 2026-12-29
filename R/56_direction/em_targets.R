# 56_direction/em_targets.R
# A CpG request lists the one-based positive-strand C. Each negative
# strand record comes from the G one base to its right. Hash the pUC19
# positions, orientation, depth and hundredths of a percent in base order.
source("shared/precision.R")
control_fingerprint <- function(x) {
  r <- x[order(x$base), ]
  stopifnot(!anyDuplicated(r$base),all(r$strand %in% c("F","R")))
  entries <- sprintf('[%d,"%s",%d,%d]',r$base,r$strand,r$coverage,round(r$freqC*100))
  value <- paste0("[",paste(entries,collapse=","),"]")
  digest::digest(value,algo="sha256",serialize=FALSE)
}
# Use the release's gzip encoder with a fixed date and no embedded path,
# so the target bytes can also be checked against the returned manifest.
write_request <- function(sites,path) {
  lines <- c("chrom\tbase",paste(sites$chrom,sites$base,sep="\t"))
  contents <- paste0(paste(lines,collapse="\n"),"\n")
  gzip <- reticulate::import("gzip",convert=FALSE)
  builtin <- reticulate::import_builtins(convert=FALSE)
  out <- builtin$open(path,"wb")
  on.exit(out$close())
  writer <- gzip$GzipFile(filename="",mode="wb",fileobj=out,mtime=0L)
  writer$write(builtin$bytes(contents,"ascii"))
  writer$close()
  invisible(path)
}
