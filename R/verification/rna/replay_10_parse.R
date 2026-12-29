# verification/rna/replay_10_parse.R
# From research/R in cleave run   Rscript verification/rna/replay_10_parse.R
# Isolate three input choices supported by the earlier, printed R expression.
# Recording that a program parsed is not evidence that a particular mode ran.
# Use only the reviewed expression and fresh destinations. The original
# received a destination path, a Salmon root and a selected cohort.
original <- "../investigations/rna"
log <- file.path(original,"logs/analyze_salmon_parse.log")
quant <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/rna/public_salmon")
replay <- Sys.getenv("RNA_PARSE_REPLAY",file.path(Sys.getenv("TMPDIR"),"salmon_parsed"))
expected <- "558e0a19bfe2b89eb8ed3537cf1e2912bb77ecd34c49ccbd051635f4bad5f3db"
stopifnot(digest::digest(file=log,algo="sha256")==expected)
raw <- readLines(log)
stopifnot(tail(raw,1)=="Parsed OK")
expression_call <- parse(text=head(raw,-1L),keep.source=FALSE)[[1L]]
stopifnot(identical(expression_call[[1L]],as.name("expression")))
source_body <- as.expression(as.list(expression_call)[-1L])
stopifnot(!dir.exists(replay),dir.create(replay,recursive=TRUE))
script <- file.path(replay,"before_subsets.R")
lines <- unlist(lapply(source_body,deparse,width.cutoff=150L))
writeLines(lines,script)
stopifnot(identical(parse(file=script,keep.source=FALSE),source_body))
files <- c("public_rnaseq_biology.tsv","gencode_vM10_genes_bed_coordinates.tsv",
           "gencode_vM10_transcript_gene.tsv")
cat("Recovered",length(source_body),"expressions from",log,"in",replay,"\n")
# In the earlier all mode, the p12 basenames would coincide with
# results from the p12-only import. Never let one replay replace another.
for (stage in c("all","p12","adult")) {
  directory <- file.path(replay,stage)
  stopifnot(dir.create(directory),all(file.copy(file.path(original,"tables",files),directory)))
  args <- c(script,directory,quant,stage)
  cat(format(Sys.time(),tz="UTC"),"Rscript",paste(args,collapse=" "),"\n")
  status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(args))
  if (status!=0L) stop("Stopped in ",stage," status ",status)
  output <- list.files(directory,pattern="^salmon_",full.names=TRUE)
  print(data.frame(stage,file=basename(output),bytes=file.size(output)))
}
