# From research/R in mariner_env   Rscript verification/rna/replay_65p_inputs.R
# All three original scripts take an output directory. Isolate it in
# the new project, gzip large text tables without changing their contents.
root <- Sys.getenv("METH5_CODEX","/data2/codex")
original <- "../reviews/opus_audit/meth_result5"
output <- Sys.getenv("METH5_REPLAY","verification/rna/iterations/65_panels/source")
stopifnot(dir.create(output,recursive=TRUE,showWarnings=FALSE))
for (which in c("handoff","states","tss")) {
  path <- switch(which,handoff="../reviews/audit_methylation/correct_gene_handoff.R",
    states=file.path(original,"code/classify_states.R"),
    tss=file.path(original,"verify/code/export_tss.R"))
  cat(which,path,digest::digest(file=path,algo="sha256"),"\n")
  folder <- file.path(output,which)
  stopifnot(dir.create(folder))
  target <- new.env(parent=globalenv())
  target$commandArgs <- function(trailingOnly=FALSE) if (which=="tss") folder else c(root,folder)
  target$write.table <- function(x,file,...) {
    if (inherits(file,"connection")) {
      # write.table opens and closes the source's unopened gzfile.
      stopifnot(!isOpen(file))
    } else {
      stopifnot(dirname(file)==folder)
      if (nrow(x)>1000) {
        file <- gzfile(paste0(file,".gz"),"wt")
        on.exit(close(file))
      }
    }
    utils::write.table(x,file=file,...)
  }
  eval(parse(file=path),envir=target)
  print(list.files(folder))
}
cat("Captured annotated GST, paired DNA, both TSS definitions and all historical states in",output,"\n")
