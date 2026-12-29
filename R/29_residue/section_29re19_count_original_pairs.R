# 29_residue/section_29re19_count_original_pairs.R
# Can disjoint-window midpoint counting recover the gene-level H3K27me1 and H3K27me3 measurements?
# Unit    an autosomal paired template at minimum MAPQ 30 in one of 16 adult libraries
# Inputs  29re18 windows, 20a public metadata, 29c09 and c12 library identities, retained fragment Parquets
# Outputs 29_residue/tables/ recount_pairs.tsv.gz and recount_pair_sources.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re19_count_original_pairs.R

library(data.table)
setDTthreads(1L)
source("29_residue/recount_windows.R")
out <- recount_root
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
windows <- fread(file.path(out,"recount_genes.tsv"))
libraries <- fread("20_fragments/tables/public_metadata.tsv")
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
assays <- c(me1="H3K27me1",adult="H3K27me3")
roster <- rbindlist(lapply(names(assays),function(tag)
  fread(file.path(study_tables,paste0("coding_",tag,"_libraries.tsv")))),idcol="tag")
roster[,tag:=rep(names(assays),each=8L)]
stopifnot(nrow(roster)==16L,all(roster$rep==rep(1:4,4L)),!anyDuplicated(roster$key))

# 29re19.1  Assign positions by alternating inside and outside intervals ----
# A midpoint exactly at the start belongs to its window. At the
# end coordinate it no longer does. Every window must be disjoint
# before an odd insertion slot identifies its row.
boundaries <- lapply(autos,function(chr) {
  i <- which(windows$chrom==chr)
  j <- i[order(windows$start[i])]
  limits <- as.vector(rbind(windows$start[j],windows$end[j]))
  stopifnot(length(j)>0L,all(diff(limits)>=0))
  list(indices=j,edges=limits)
})
print(head(boundaries[[1L]]$edges))
print(windows[head(boundaries[[1L]]$indices,3L),.(landmark,chrom,start,end)])

# 29re19.2  Maintain one denominator across all disjoint windows ----
# The earlier central base of an even span lies at
# left + floor((span+1)/2) - 1. Keep every qualifying fragment
# in the library depth even when it misses all measured sites.
measure_sample <- function(i) {
  s <- roster[i]
  record <- libraries[run_accession==s$key]
  expected <- paste0(assays[[s$tag]],"Late",if (s$condition=="ctrl") "Ctrl" else "Mut",s$rep)
  archive <- if (s$tag=="me1") "fragments" else "polycomb/fragments"
  path <- file.path(root,archive,paste0(s$key,".parquet"))
  stopifnot(nrow(record)==1L,record$public_name==expected,expected==s$label,record$age==s$age,record$sex==s$sex)
  stream <- file(path,"rb")
  sha <- paste0(openssl::sha256(stream))
  close(stream)
  if (sha!=s$sha256) stop("Fragment source changed in ",s$key)
  pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
  table <- pq$ParquetFile(path)
  on.exit(table$close())
  blocks <- table$iter_batches(batch_size=1000000L,use_threads=FALSE,columns=as.list(c("ch","left","span","mapq")))
  assigned <- integer(nrow(windows))
  observed <- eligible <- 0
  repeat {
    batch <- reticulate::iter_next(blocks)
    if (is.null(batch)) break
    x <- as.data.table(reticulate::py_to_r(batch$to_pandas(use_threads=FALSE)))
    stopifnot(min(x$span)>0,all(x$ch %in% 1:19))
    observed <- observed+nrow(x)
    use <- x[mapq>=30L]
    eligible <- eligible+nrow(use)
    for (chr in unique(use$ch)) {
      b <- boundaries[[chr]]
      mid <- use[ch==chr,left+(span+1L)%/%2L-1L]
      slot <- findInterval(mid,b$edges)
      hit <- (slot[slot%%2L==1L]+1L)%/%2L
      assigned[b$indices] <- assigned[b$indices]+tabulate(hit,nbins=length(b$indices))
    }
  }
  stopifnot(observed==s$expected,eligible==s$map30)
  field <- paste(s$tag,s$condition,s$rep,sep="_")
  info <- data.table(field=field,path=path,sha256=sha,n_windows=nrow(windows),mean_raw=mean(assigned),depth=eligible)
  info[,key:=s$key]
  value <- data.table(count=assigned,score=historical_log(.25+assigned*1e6/eligible))
  setnames(value,c(paste0(field,"_N"),field))
  cat(field,s$key,eligible,"eligible and",sum(assigned),"summit hits\n")
  list(counts=value,source=info)
}
result <- parallel::mclapply(seq_len(nrow(roster)),measure_sample,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(result,inherits,TRUE,"try-error"))) stop("Inspect the individual coverage log")
values <- do.call(cbind,lapply(result,"[[","counts"))
write_precise(cbind(windows[,.(landmark)],values),file.path(out,"recount_pairs.tsv.gz"))
write_precise(rbindlist(lapply(result,"[[","source")),file.path(out,"recount_pair_sources.tsv"))
cat("Saved",nrow(windows)*nrow(roster),"per-site counts in",out,"\n")
