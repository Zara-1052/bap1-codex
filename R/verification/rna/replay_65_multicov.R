# From research/R using mariner_env, for each HISTONE_CHUNK from 1 through 16
# Rscript verification/rna/replay_65_multicov.R
# The original counting job was stopped after 493 lines. Repeat the
# same command in sorted blocks to retain the complete reference.
root <- "65_histones/01_runs/partitions"
target <- "verification/rna/iterations/65_multicov"
dir.create(target,recursive=TRUE,showWarnings=FALSE)
chunk <- as.integer(Sys.getenv("HISTONE_CHUNK","1"))
stopifnot(chunk %in% 1:16)
samples <- read.delim(file.path(root,"samples.tsv"))
x <- read.delim(file.path(root,"windows.bed"),header=FALSE,col.names=c("chrom","start","end"))
groups <- split(order(x$chrom,x$start,x$end,method="radix"),cut(seq_len(nrow(x)),16L))
bed <- tempfile(fileext=".bed")
selected <- x[groups[[chunk]],]
write.table(selected,bed,row.names=FALSE,col.names=FALSE,quote=FALSE,sep="\t")
out <- file.path(target,sprintf("%02d.tsv",chunk))
stopifnot(!file.exists(out))
command <- "/data2/codex/work/environments/mariner_env/bin/bedtools"
status <- system2(command,c("multicov","-q","15","-bams",shQuote(samples$bam),"-bed",bed),stdout=out)
d <- read.delim(out,header=FALSE)
stopifnot(status==0L,nrow(d)==nrow(selected),ncol(d)==11L,
       all(d[[1]]==selected$chrom),all(d[[2]]==selected$start),all(d[[3]]==selected$end))
print(colSums(d[4:11]))
cat("Block",chunk,"matched keys",nrow(d),"\n")
