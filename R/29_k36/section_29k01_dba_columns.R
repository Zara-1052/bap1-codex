# 29_k36/section_29k01_dba_columns.R
# Which molecules and columns are represented in the H3K36me3 DiffBind object?
# Unit    One reported region by individual library in a saved DBA object.
# Inputs  Laboratory H3K36me3 DiffBind RDS and the two H3K36me2 score releases.
# Outputs 29_k36/tables/ both raw and normalized me3 counts and all source identities.
# From research/R in mariner_env run
# Rscript 29_k36/section_29k01_dba_columns.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_k36/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
lab <- "/data2/rs_256/workdir/DPA"
repo <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
object <- file.path(repo,"peaks/H3K36me3/all/diffbind_H3K36me32_all_object.rds")
names2 <- paste0("260221_H3K36me2_",c("summits","nosummits"))
di <- file.path(lab,"H3K36me2",names2,paste0(names2,"_normalized_counts.csv"))
dba <- readRDS(object)
x <- dba$binding
ids <- as.character(dba$samples$SampleID)
stopifnot(inherits(dba,"DBA"),nrow(x)==39675L,ncol(x)==15L,length(dba$peaks)==12L,
          identical(ids,unname(colnames(x)[4:15])))
print(dba$samples[,c("SampleID","Factor","Condition","Replicate")])
print(dba$norm$DESeq2[c("lib.method","lib.sizes","norm.method","norm.facs")])

# 29k01.1  Check raw reads against the displayed score in every column ----
# Restrict the ratio to positive counts. The same multiplier must
# also predict zero scores and reproduce the whole binding matrix.
raw <- scores <- data.table(chrom=dba$chrmap[x[,"CHR"]],start=as.integer(x[,"START"])-1L,
                            end=as.integer(x[,"END"]))
raw <- copy(raw)
stopifnot(all(scores$start<scores$end),!anyDuplicated(scores,by=coordinates))
scales <- list()
for (i in seq_along(ids)) {
  peak <- dba$peaks[[i]]
  reads <- peak$Reads
  score <- peak$Score
  stopifnot(all(peak$start==scores$start+1L & peak$end==scores$end),
            all(as.character(peak$seqnames)==scores$chrom),all(is.finite(score)),
            all(reads>=0 & reads==round(reads)),max(abs(x[,i+3L]-score))<1e-10)
  ratio <- median(score[reads>0]/reads[reads>0])
  error <- max(abs(score-reads*ratio))
  stopifnot(error<1e-7)
  raw[,(ids[i]):=as.integer(reads)]
  scores[,(ids[i]):=score]
  scales[[i]] <- data.table(sample=ids[i],factor=ratio,max_deviation=error)
}
print(rbindlist(scales))
write_precise(rbindlist(scales),file.path(out,"k36me3_normalization.tsv"))
write_precise(scores,file.path(out,"k36me3_dba.tsv.gz"))
write_precise(raw,file.path(out,"k36me3_raw.tsv.gz"))

# 29k01.2  Keep both summit-centred and uncentred H3K36me2 releases ----
# These CSVs give normalized scores. Do not round them to counts.
sets <- list(k36me3=scores)
for (i in 1:2) {
  d <- fread(di[i])
  d <- d[,-1L,with=FALSE]
  setnames(d,"seqnames","chrom")
  d[,start:=start-1L]
  stopifnot(all(d$end-d$start==d$width))
  sets[[c("k36me2","k36me2full")[i]]] <- d
}
print(vapply(sets,nrow,integer(1L)))
paths <- c(object,di)
write_precise(data.table(path=paths,sha256=fingerprint(paths)),file.path(out,"count_files.tsv"))
saveRDS(sets,file.path(out,"count_tables.rds"))
cat("Saved H3K36me3 multipliers, counts and H3K36me2 input scores in",out,"\n")
