# Rscript verification/core/check_archived_scratch.R
# Reproduce the checks that preceded retirement of transient rows and
# contact maps. Never request a release. Use one chromosome at a time.
# Exact integers, sample IDs and file identities only. 01c and counts.R
# cover the separate BigWig precision and NumPy comparisons.
library(data.table)
setDTthreads(1L)
dir <- "verification/core"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
tabix <- file.path(work,"environments/mariner_env/bin/tabix")
tag <- Sys.getenv("BAP1_ARCHIVE_PASS","audit1")
receipts <- file.path(dir,"iterations",tag)
dir.create(receipts,recursive=TRUE,showWarnings=FALSE)
sha <- function(f) digest::digest(file=f,algo="sha256")
input <- fread("01_measurements/tables/count_sources.tsv")
libraries <- readRDS("01_measurements/tables/library_qc.rds")
record <- readLines("../logs/cpg_pack_scratch.log")
adult_log <- readLines("../logs/adult_duplicate_scratch.log")
old <- fread("../investigations/counts/results/aligned.tsv")
early <- fread("01_measurements/tables/counts_P12_by_chr.tsv")
adult <- fread("01_measurements/tables/comparisons_by_chr.tsv")
fields <- c("num_mC","num_hmC","num_modC","num_C","num_total")
checks <- fread("verification/core/count_arrays.tsv")
stopifnot(nrow(checks)==38L,all(checks$different==0),nrow(input)==16L)

# 1. Recreate the six-column temporary matrix from each source. Check
# every matched value and the contribution from positions absent in an
# input. The packed tensor is the independently saved 01c result.
reconstruct <- function(k) {
    chrom <- paste0("chr",k)
    path <- file.path(receipts,paste0(chrom,".tsv"))
    if (file.exists(path) && Sys.getenv("BAP1_CONTINUE_ARCHIVE")=="yes") {
        completed <- fread(path)
        stopifnot(nrow(completed)==16L,all(completed$unmatched==0),all(completed$outside==0),
                  all(completed$unequal==0),setequal(completed$sample_id,input$sample_id))
        return(completed)
    }
    pos <- readRDS(file.path("01_measurements/sites",paste0(chrom,".rds")))$pos
    rows <- list()
    for (age in c("P12","adult")) {
        ids <- libraries$sample_id[libraries$stage==age]
        raw <- readRDS(file.path("01_measurements/counts",age,paste0(chrom,".rds")))
        stopifnot(identical(ids,dimnames(raw)[[2]]),identical(fields,dimnames(raw)[[3]]))
        archive <- file.path(work,"retained/quant",age,paste0(chrom,".npz"))
        current <- sha(archive)
        if (age=="adult") stopifnot(old$sha256[old$chrom==chrom]==current)
        else stopifnot(any(startsWith(record,paste("verified",chrom,archive,current,8,""))))
        for (id in ids) {
            f <- input$path[match(id,input$sample_id)]
            d <- fread(cmd=paste(shQuote(tabix),shQuote(f),k),header=FALSE,sep="\t",
                       select=c(2L,4L,5L,3L,6L,7L),showProgress=FALSE)
            setnames(d,c("one_based",fields))
            i <- match(d$one_based-1L,pos)
            if (anyNA(i) || anyDuplicated(i)) {print(head(d[is.na(i)|duplicated(i)]));stop("Position failure")}
            counts <- as.matrix(d[,..fields])
            mismatch <- counts!=raw[i,id,]
            other <- colSums(raw[,id,])-colSums(counts)
            if (any(mismatch) || any(other!=0)) {
                print(head(d[rowSums(mismatch)>0])); print(other); stop(chrom," ",id)
            }
            rows[[id]] <- data.table(stage=age,chrom=chrom,sample_id=id,rows=nrow(d),
               cells=length(counts),outside=sum(abs(other)),unmatched=sum(is.na(i)),
               unequal=sum(mismatch),archive_sha=current,npy_bytes=nrow(d)*24+128)
        }
    }
    result <- rbindlist(rows)
    fwrite(result,path,sep="\t")
    cat(chrom,sum(result$rows),"source rows checked\n")
    result
}
data <- rbindlist(parallel::mclapply(1:19,reconstruct,mc.cores=3L))
stopifnot(nrow(data)==304L)
data[early,on=c("chrom","sample_id"),n_expected:=i.n_rows]
data[adult,on=c("chrom","sample_id"),n_expected:=i.n_recorded]
stopifnot(all(data$rows==data$n_expected))
print(data[,.(matrices=.N,rows=sum(rows),cells=sum(cells),npy_bytes=sum(npy_bytes)),by=stage])
# Each temporary file stored six signed 32-bit fields per row and an
# aligned 128-byte header. These are size checks, not a claim that any
# retired file was independently hashed or recovered.
for (chrom in unique(data$chrom)) {
    bytes <- sum(data$npy_bytes[data$chrom==chrom & data$stage=="P12"])
    one <- record[startsWith(record,paste("verified",chrom,""))]
    stopifnot(length(one)==1L,endsWith(one,sprintf(" %.0f",bytes)))
}
stopifnot(any(adult_log==sprintf("verified disposable copies %.0f",sum(data$npy_bytes[data$stage=="adult"]))))
fwrite(data,file.path(dir,"transient_counts.tsv"),sep="\t")

# 2. Read each published source record independently of the retained
# map record. The source file can be absent while its logged digest,
# the recorded conversion input and the map digest still agree.
historical <- unlist(lapply(c("nuclear_scratch","extra_map_scratch"),function(x)
                     readLines(file.path("../logs",paste0(x,".log")))))
verified <- historical[startsWith(historical,"verified ")]
mapped <- lapply(strsplit(verified," ",fixed=TRUE),function(x) {
    name <- sub("^GSE339018_","",sub("[.]allValidPairs.hic$","",basename(x[2])))
    directory <- "../investigations/nuclear/results"
    src <- jsonlite::read_json(file.path(directory,paste0(name,"_source.json")))
    target <- jsonlite::read_json(file.path(directory,paste0(name,"_25000.json")))
    file <- file.path(work,"retained/nuclear/hic",paste0(name,".25000.cool"))
    stopifnot(src$label==name,target$label==name,src$file==basename(x[2]),
        endsWith(src$source,paste0("/GSE339018/suppl/",src$file)),src$size==as.numeric(x[3]),
        src$sha256==x[4],target$input==x[4],target$resolution==25000,
        file==x[5],file.size(file)==target$size,sha(file)==x[6],target$sha256==x[6])
    if (file.exists(x[2])) stopifnot(sha(x[2])==x[4])
    data.frame(name,source_available=file.exists(x[2]),source_sha=x[4],
               resolution=target$resolution,retained_bytes=file.size(file),retained_sha=x[6])
})
maps <- rbindlist(mapped)
stopifnot(nrow(maps)==7L,!anyDuplicated(maps$name))
fwrite(maps,file.path(dir,"retained_maps.tsv"),sep="\t")
cat(nrow(maps),"verified 25 kb maps,",sum(maps$source_available),"historical raw files remain\n")
