# 47_progression/section_47c_independent_acetylation.R
# Does an independent normal acetylation measurement give the same ordering?
# Unit: a fully covered mm10 interval in one IP or input BigWig.
# Inputs: 47a exact queries, original P7/P21 Laas tracks and P20 Zhao IP.
# Outputs: 47_progression/tables/independent_{measurements.tsv.gz,qc.tsv,
# measurements.rds,probes.tsv}. Working directory: research/R
# Rscript 47_progression/section_47c_independent_acetylation.R

source("shared/measurements.R")
source("shared/precision.R")
tables <- "47_progression/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
queries <- readRDS(file.path(tables,"exact_queries.rds"))
samples <- read.delim("../investigations/polycomb/results/laas_original_files.tsv",quote="")
files <- setNames(file.path(work,"retained/polycomb/laas_bw",paste0(samples$gsm,".bw")),
                  paste(samples$age,samples$role,sep="_"))
files["P20_IP"] <- file.path(work,"downloads/nuclear/GSE339012_H3K27ac_IVEd14_ctrl.bigwig")
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)
data.table::setDTthreads(1L)

# 1. Integrate the actual run lengths. Unlike the continuous grid in
# 47b, these sources can have gaps. A zero-height run is observed signal.
# A partially covered query is kept in the table with a missing measurement.
integral <- function(left,right,value,start,end,np) {
  prefix <- c(0,array_from_file(np$cumsum(np$array((right-left)*value),dtype="float64")))
  at <- function(x) {
    k <- findInterval(x,right,left.open=TRUE)
    j <- pmin(k+1L,length(left))
    partial <- pmax(0,x-left[j])*value[j]
    partial[k==length(left)] <- 0
    prefix[k+1L]+partial
  }
  at(end)-at(start)
}

# 2. Compare twelve complete queries per chromosome to a direct read.
# Generate indices among complete rows only, keeping the source seed.
measure <- function(label) {
  file <- files[[label]]
  sha <- digest::digest(file=file,algo="sha256")
  reader <- rtracklayer::BigWigFile(file)
  decoder <- reticulate::import("pyBigWig",convert=FALSE)$open(file)
  on.exit(decoder$close())
  np <- reticulate::import("numpy",convert=FALSE)
  summaries <- probes <- list()
  values <- rep(NA_real_,nrow(queries))
  for (chr in sort(unique(queries$chrom),method="radix")) {
    i <- which(queries$chrom==chr)
    n <- unname(sizes[chr])
    interval <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n))
    run <- rtracklayer::import(reader,which=interval)
    a <- BiocGenerics::start(run)-1L
    b <- BiocGenerics::end(run)
    stopifnot(GenomeInfoDb::seqlengths(reader)[chr]==n,all(tail(a,-1)>=head(b,-1)),
        all(a<b),a[1]>=0L,tail(b,1)<=n,all(is.finite(run$score)),min(run$score)>=0)
    start <- queries$start[i]
    end <- queries$end[i]
    width <- integral(a,b,rep(1,length(a)),start,end,np)
    area <- integral(a,b,run$score,start,end,np)
    ok <- width==end-start
    values[i[ok]] <- pmax(0,area[ok]/width[ok])
    rng <- np$random$default_rng(4213L+as.integer(sub("chr","",chr)))
    pos <- array_from_file(rng$choice(as.integer(sum(ok)),12L,replace=FALSE))+1L
    picked <- i[which(ok)[pos]]
    exact <- vapply(picked,function(j) reticulate::py_to_r(decoder$stats(chr,as.integer(queries$start[j]),
          as.integer(queries$end[j]),type="mean",exact=TRUE))[[1]],numeric(1))
    error <- abs(values[picked]-exact)
    if (any(error > 1e-7+1e-6*abs(exact))) stop(label," ",queries$id[picked[which.max(error)]])
    probes[[chr]] <- data.frame(mark=label,queries[picked,c("chrom","start","end","panel","id")],
                                 integrated=values[picked],exact,error)
    summaries[[chr]] <- data.frame(chrom=chr,segments=length(a),query=length(i),complete=sum(ok),
        genomic_coverage=sum(b-a),tested=length(picked),mark=label,path=file,input_sha=sha)
    cat(label,chr,sum(ok),"/",length(i),"complete\n")
  }
  list(value=values,qc=do.call(rbind,summaries),tests=do.call(rbind,probes))
}
results <- parallel::mclapply(names(files),measure,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(names(files)[bad[1]]," ",results[[bad[1]]])
measurements <- data.frame(queries,setNames(lapply(results,"[[","value"),names(files)))
print(colSums(is.na(measurements[names(files)])))
saveRDS(measurements,file.path(tables,"independent_measurements.rds"))
write_precise(measurements,file.path(tables,"independent_measurements.tsv.gz"),digits=10)
write_precise(do.call(rbind,lapply(results,"[[","qc")),file.path(tables,"independent_qc.tsv"))
write_precise(do.call(rbind,lapply(results,"[[","tests")),file.path(tables,"independent_probes.tsv"))
cat("Individual track measurements and probes in",tables,"\n")
