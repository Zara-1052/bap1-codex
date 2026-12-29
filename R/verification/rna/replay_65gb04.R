# From research/R in diffbind   Rscript verification/rna/replay_65gb04.R
# The archived August summaries lack per-region identities, fitted
# parameters, designs and q values. Compare them in memory. No source
# writes are evaluated. The two additional mediation fits in 65gb04
# have no historical counterparts and are tested separately.
source("verification/rna/gst_checks.R")
stopifnot(as.character(packageVersion("DESeq2"))=="1.46.0")
folder <- file.path(run_tables,"aug_fits")
checks <- list()
compare_fit <- function(id,r,dds) {
  current <- readRDS(file.path(folder,paste0(id,".rds")))
  reference <- as.data.frame(r)
  reference$dispersion <- DESeq2::dispersions(dds)
  reference$call <- ifelse(!is.na(r$padj) & r$padj<.05,sign(r$log2FoldChange),0L)
  x <- current$counts
  parts <- lapply(names(reference),function(field) {
    part4(paste(id,field),x[[field]],reference[[field]],sign_test=field=="log2FoldChange",
           cut=if(field=="padj") .05 else NULL)
  })
  design <- model.matrix(DESeq2::design(dds),as.data.frame(SummarizedExperiment::colData(dds)))
  parts <- c(parts,list(
    part4(paste(id,"libraries"),rownames(current$design),colnames(dds)),
    part4(paste(id,"matrix"),current$design,design),
    part4(paste(id,"factor"),current$factors,DESeq2::sizeFactors(dds)),
    part4(paste(id,"integers"),read_gst("raw_aug.rds")$raw[,colnames(dds)],DESeq2::counts(dds))))
  checks[[id]] <<- do.call(rbind,parts)
  cat(id,nrow(x),"sites,",sum(reference$call!=0),"calls,",sum(!checks[[id]]$pass),"disagreements\n")
}
# Evaluate only setup statements ending just before first fit execution.
# Insert a comparison immediately after results() while the original
# count matrix, filtering metadata and full fitted values are available.
setup <- function(path,last,breakpoint,edit) {
  text <- readLines(path)
  cut <- grep(last,text)
  stopifnot(length(cut)==1L)
  text <- text[seq_len(cut-1L)]
  text <- text[!startsWith(text,"here <-")]
  stopifnot(!any(grepl("write[.]|saveRDS|sink[(]|system[(]|unlink[(]",text)))
  i <- grep(breakpoint,text,fixed=TRUE)
  stopifnot(length(i)==1L)
  text[i] <- edit(text[i])
  cat(path,"setup through line",cut-1L,"\n")
  env <- new.env(parent=globalenv())
  eval(parse(text=text),env)
  env
}
a <- setup(file.path(old_runs,"code/aug_s48_sensitivity.R"),"^r14 <-","r <- results(",function(line) {
  sub("; r\\$padj.*","; compare_fit(if(length(keep)==14) 'primary' else 'without',r,dds); invisible(NULL)",line)
})
a$fit(a$cols)
a$fit(setdiff(a$cols,"S48mut1"))
b <- setup(file.path(old_runs,"verify/code/v_aug_refit.R"),"^best <-","r <- results(",function(line) {
  paste0(line,"; compare_fit(id,r,dds)")
})
run <- function(id,keep,formula,filter) {
  b$id <- id
  invisible(b$fit(keep,formula,filter))
}
run("plain",b$all14,~geno,TRUE)
run("no_filter",b$all14,~geno,FALSE)
run("by_date",b$all14,~run+geno,TRUE)
for (name in b$cols) {
  run(paste0("drop_",name),b$cols!=name,~geno,TRUE)
  invisible(gc())
}
stopifnot(length(checks)==19L)
finish_arrays(checks,"b04_models")
print(sessionInfo())
