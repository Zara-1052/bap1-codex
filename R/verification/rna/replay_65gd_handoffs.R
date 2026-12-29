# Rscript verification/rna/replay_65gd_handoffs.R from research/R.
# Use mariner_env with astra-R and one BLAS thread. Redirect both old
# annotation scripts and all six handoff variants to a new folder.
folder <- file.path("verification/rna/iterations/gst",Sys.getenv("GST_HANDOFF_CHECK","handoffs"))
if (dir.exists(folder)) stop("Use a fresh GST_HANDOFF_CHECK name")
dir.create(folder,recursive=TRUE)
dir.create(file.path(folder,"results"))
path <- normalizePath("../reviews/opus_audit/gst_runs/code")
for (source_name in c("annotate_aug.R","annotate_feb_full.R")) {
  code <- readLines(file.path(path,source_name))
  code[startsWith(code,"scr <-")] <- "scr <- destination"
  code[startsWith(code,"here <-")] <- "here <- destination"
  stopifnot(!any(grepl("scratch|unlink[(]|system[(]",code[!startsWith(code,"#")])))
  context <- new.env()
  context$destination <- normalizePath(folder)
  eval(parse(text=code),context)
  rm(context)
  invisible(gc())
}
# The original August list is ordered by Unicode code point.
a <- read.delim(file.path(folder,"aug_annotated.tsv.gz"),quote="",comment.char="")
symbols <- sort(unique(na.omit(a$SYMBOL)),method="radix")
writeLines(symbols,file.path(folder,"aug_gst_symbols.txt"))
release <- c("","","feb_reannotated.tsv.gz","","aug_annotated.tsv.gz","aug_annotated.tsv.gz")
tie <- c("source","position","source","source","source","position")
old <- readLines(file.path(path,"handoff_param.R"))
stopifnot(sum(startsWith(old,"args <- commandArgs"))==1L,
          !any(grepl("unlink[(]|system[(]|file.remove",old)))
old[startsWith(old,"args <- commandArgs")] <- "args <- supplied"
for (i in seq_along(release)) {
  label <- paste0("H",i)
  table <- if(nzchar(release[i])) file.path(folder,release[i]) else ""
  subset <- if(i==4L) file.path(folder,"aug_gst_symbols.txt") else ""
  context <- new.env()
  context$supplied <- c("/data2/codex",file.path(folder,label),table,tie[i],subset)
  cat(label,format(Sys.time()),"starting\n")
  eval(parse(text=old),context)
  stopifnot(length(list.files(file.path(folder,label),pattern="[.]tsv$"))==9L)
  cat(label,format(Sys.time()),"complete\n")
  rm(context)
  invisible(gc())
}
print(sessionInfo())
