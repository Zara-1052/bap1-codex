# verification/chromatin/check_23co06.R
# Run from research/R with Rscript verification/chromatin/check_23co06.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Exact checks of every changed 50 bp label from independent interval
# arithmetic and direct BigWig base queries. Keep all tied heights and
# compare the entire histogram per chromosome, including unreadable
# and masked cells. Dates and release-specific thresholds are separate.
a <- "28_redteam/tables"
b <- file.path(corrections,"28_redteam")
c <- file.path(corrections,"28_redteam_half_open")
roster <- fread("24_scale/tables/trace/version_hashes.tsv")
beds <- readRDS("31_panels/tables/paper_peaks.rds")$adult$K119ub[sign==1L]
gain <- beds[,.(chrom=Peak_Chr,start=as.integer(Peak_Start),end=as.integer(Peak_End))]
manual <- fread(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
               "mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"),
               header=FALSE,select=1:3,col.names=c("chrom","start","end"))
# Only those starts or ends aligned with a grid edge can change a bin.
# Query a base inside that 50 bp span in all 12 plotted tracks directly.
bw <- reticulate::import("pyBigWig",convert=TRUE)
read_bins <- function(path,sites) {
  handle <- bw$open(path)
  on.exit(handle$close())
  values <- vapply(seq_len(nrow(sites)),function(k) {
    bases <- as.numeric(handle$values(sites$chrom[k],sites$start[k],sites$end[k],numpy=TRUE))
    bases[is.na(bases)] <- 0
    stopifnot(length(bases)==50L,all(bases==bases[1L]))
    bases[1L]
  },numeric(1))
  values
}
changed <- list()
for (j in 1:19) {
  chr <- paste0("chr",j)
  x <- gain[chrom==chr]
  candidates <- sort(unique(c(x[start%%50L==0,start-1050L],x[end%%50L==0,end+1000L])))
  before <- findInterval(candidates+49L,sort(x$start-1000L))>findInterval(candidates,sort(x$end+1001L))
  start_only <- findInterval(candidates+49L,sort(x$start-1001L))>findInterval(candidates,sort(x$end+1001L))
  both <- findInterval(candidates+49L,sort(x$start-1001L))>findInterval(candidates,sort(x$end+1000L))
  lab <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
  mask <- manual[chrom==chr]
  masked <- findInterval(candidates+49L,sort(mask$start))>findInterval(candidates,sort(mask$end+1L))
  changed[[chr]] <- data.table(chrom=chr,start=candidates,end=candidates+50L,before,start_only,both,
       masked,lab=lab[candidates%/%50L+1L])[before!=start_only | start_only!=both]
}
sites <- rbindlist(changed)
values <- vapply(roster$plotted,read_bins,numeric(nrow(sites)),sites=sites)
colnames(values) <- roster$lib
sites[,observed:=rowSums(values)>0]
print(sites[,.(changed=.N,signal=sum(observed),readable=sum(observed & lab<7L),
               quiet=sum(observed & lab<=1L)),by=.(before,start_only,both)])
write_precise(cbind(sites,values),file.path(evidence,"23co_gain_windows.tsv.gz"))

# Apply each reassignment directly to the frequency table. A reallocated
# site subtracts one at its previous label and adds one at its next one.
edits <- melt(cbind(sites,values)[observed==TRUE],measure.vars=roster$lib,
              variable.name="lib",value.name="height",variable.factor=FALSE)
combine <- function(d) d[,.(bins=sum(bins)),by=.(height,lab,masked,up,lib)][bins!=0][order(lib,lab,masked,up,height)]
for (chr in c(paste0("chr",1:19),"chrX")) {
  name <- file.path("bins",paste0(chr,".rds"))
  old <- readRDS(file.path(a,name))$distribution
  remove <- edits[chrom==chr,.(height,lab,masked,up=before,lib,bins=-1L)]
  for (step in c("start_only","both")) {
    directory <- if(step=="start_only") b else c
    add <- edits[chrom==chr,.(height,lab,masked,up=get(step),lib,bins=1L)]
    implied <- combine(rbind(old,remove,add))
    actual <- combine(readRDS(file.path(directory,name))$distribution)
    if (!identical(as.data.frame(implied),as.data.frame(actual))) {
      print(head(implied[!actual,on=names(actual)]))
      stop("Inconsistent histogram on ",chr," at ",step)
    }
  }
}
keys <- list(percentile_counts="chrom",percentile_support="lib",quiet_p99=c("lib","set"),
             reference_sets=c("population","excluded"),claim1_top1pct_composition="lib")
files <- paste0(names(keys),".tsv")
rest <- setdiff(list.files(b,"[.]tsv$"),files)
for (directory in c(b,c)) {
  unchanged <- unchanged_files(a,directory,rest)
  report <- rbindlist(lapply(seq_along(files),function(i) audit_export(a,directory,files[i],keys[[i]])))
  label <- basename(directory)
  write_precise(report,file.path(evidence,paste0("23co_",label,".tsv")))
  print(report[changed>0,.(table,field,changed,max_abs)])
  cat(label,nrow(unchanged),"unchanged exports including date-level and mean offsets.\n")
}
cat("Both histogram changes verified at every changed position and library.\n")
