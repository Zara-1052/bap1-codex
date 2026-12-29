# Rscript verification/external/check_44ab.R
# Check fresh counts and all independently generated intervals against
# MethylSeekR 1.46.0 as well as the retained run. The archived means
# have 15 significant digits. All discrete and count fields are exact.
envs <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments")
.libPaths(c(file.path(envs,"segmentation-R"),file.path(envs,"mariner_env/astra-R"),.libPaths()))
suppressPackageStartupMessages({
  library(BSgenome.Mmusculus.UCSC.mm10)
  library(MethylSeekR)
})
stopifnot(packageVersion("MethylSeekR")=="1.46.0")
source("verification/core/compare.R")
source("44_valleys/segmentation.R")
data.table::setDTthreads(1)
print(sessionInfo())
tables <- "44_valleys/tables"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/valleys")
original <- "../investigations/valleys/results"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
ev <- list()
controls <- read_tsv(file.path(tables,"controls.tsv"))
ev$controls <- compare_tables(controls,file.path(original,"controls.tsv"),"controls")
for (mode in c("check","all")) {
  file <- paste0("segments_",mode,".tsv")
  manifest <- read_tsv(file.path(tables,file))
  archive <- read_tsv(file.path(original,file))
  stopifnot(all(archive$implementation==unname(tools::md5sum("../investigations/valleys/segment.R"))),
            all(archive$input==unname(tools::md5sum(file.path(original,"controls.tsv")))))
  fields <- setdiff(names(manifest),"md5")
  ev[[mode]] <- compare_tables(manifest[fields],archive[fields],mode)
}
check_chr <- function(chr) {
  pdf(NULL)
  on.exit(dev.off())
  raw <- read_discovery(chr)
  sha <- digest::digest(file=file.path("44_valleys/controls",paste0(chr,".bin")),algo="sha256")
  stopifnot(all(controls$sha256[controls$chrom==chr]==sha))
  checks <- list()
  for (i in which(manifest$chrom == chr)) {
    source <- manifest$source[i]
    file <- manifest$file[i]
    path <- file.path(retained,"segments",file)
    new <- file.path("44_valleys/segments",file)
    stopifnot(unname(tools::md5sum(path))==archive$md5[i], unname(tools::md5sum(new))==manifest$md5[i])
    candidate <- read_tsv(new)
    checks[[file]] <- compare_tables(candidate,path,file,numeric_fields=c("pmeth","site_mean"),rtol=1e-14)
    lengths <- GenomeInfoDb::seqlengths(Mmusculus)[chr]
    g <- GRanges(chr,IRanges(raw[,"pos"]+1L,width=1L),strand="*",
                 T=raw[,paste0(source,"_depth")],M=raw[,paste0(source,"_mod")],seqlengths=lengths)
    called <- segmentUMRsLMRs(m=g,meth.cutoff=manifest$cut[i],nCpG.cutoff=7L,PMDs=NA,
       pdfFilename=NULL,num.cores=1L,myGenomeSeq=Mmusculus,seqLengths=lengths,
       nCpG.smoothing=3L,minCover=5L)
    stopifnot(isDisjoint(called), !is.unsorted(start(called)))
    y <- data.frame(chrom=chr,start=start(called)-1L,end=end(called),cg=called$nCG,
      n=called$nCG.segmentation,N=called$T,M=called$M,pmeth=called$pmeth,type=called$type)
    tag <- paste("MethylSeekR",file)
    checks[[tag]] <- compare_tables(candidate[names(y)],y,tag,numeric_fields="pmeth",rtol=1e-14)
    cat(file, nrow(candidate), "rows\n")
  }
  do.call(rbind,checks)
}
validation <- parallel::mclapply(paste0("chr",1:19),check_chr,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(validation,is.data.frame,TRUE))
if (length(failed)) stop("chr",failed[1]," ",validation[[failed[1]]])
save_comparison(do.call(rbind,c(ev,validation)), "verification/external/44ab.tsv")
