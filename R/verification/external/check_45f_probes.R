# Rscript verification/external/check_45f_probes.R
# Repeat the 47 source draws per autosome. Use a positive-coverage Rle
# and direct coordinate differences independently of production prefix sums.
source("shared/formats.R")
data.table::setDTthreads(2L)
t <- "45_acquisition/tables"
read_table <- function(name) readRDS(file.path(t,paste0(name,".rds")))
summits <- read_table("summit_context")
gene <- read_table("gene")
tx <- read_table("transcript")
ref <- read_table("refseq")
cage <- read_table("cage")
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition")
gtf <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
# Direct BED-style conversion from GTF. Remove repeated exon bodies.
raw <- data.table::fread(cmd=paste("gzip -dc",shQuote(gtf),"| awk -F '\\t' '$3==\"exon\" {print $1\"\\t\"($4-1)\"\\t\"$5}'"),
       sep="\t",header=FALSE,col.names=c("chrom","start","end"),data.table=FALSE)
exon <- unique(raw)
repeats <- data.table::fread(file.path(input,"rmsk.txt.gz"),sep="\t",select=6:9,header=FALSE,
                            col.names=c("chrom","start","end","left"),data.table=FALSE)
island <- function(name) data.table::fread(file.path(input,paste0(name,".txt.gz")),sep="\t",
       select=2:4,header=FALSE,col.names=c("chrom","start","end"),data.table=FALSE)
point <- function(x) data.frame(chrom=x$chrom,start=x$tss,end=x$tss+1L)
regions <- list(cage=cage,transcript_start=point(tx),repeats=repeats,island=island("cpgIslandExt"),exon=exon,
                gene_start=point(gene),coding_start=point(subset(gene,type=="protein_coding")),
                refseq_start=point(ref),island_unmasked=island("cpgIslandExtUnmasked"))
np <- reticulate::import("numpy",convert=FALSE)
records <- list()
for (i in 1:19) {
  chr <- paste0("chr",i)
  grid <- readRDS(file.path("45_acquisition/annotations",paste0(chr,".rds")))
  x <- rbind(grid,summits[summits$chrom==chr,names(grid)])
  rng <- np$random$default_rng(as.integer(3123+i))
  at <- array_from_file(rng$choice(as.integer(nrow(x)),size=47L,replace=FALSE))+1L
  for (name in names(regions)) {
    sites <- regions[[name]]
    z <- sites[sites$chrom==chr, ]
    p <- x$center[at[1]]
    direct_dist <- min(pmax(0,z$start-p,p-z$end+1L))
    stopifnot(x[[name]][at[1]]==direct_dist)
    ranges <- IRanges::IRanges(z$start+1L,z$end)
    cover <- IRanges::coverage(ranges,width=max(max(z$end),max(x$end)))>0
    stopifnot(all(as.logical(cover[x$center+1L])==(x[[name]]==0)))
    depth <- IRanges::viewSums(IRanges::Views(cover,start=x$start[at]+1L,end=x$end[at]))
    field <- paste0(name,"_bp")
    if (field %in% names(x)) stopifnot(all(x[[field]][at]==depth))
    if (name %in% c("cage","transcript_start","repeats","island","exon")) {
      # Independent union of integer bases within each 500 bp window.
      ordered_start <- sort(z$start)
      ordered_end <- sort(z$end)
      for (j in seq_along(at)) {
        a <- x$start[at[j]]
        b <- x$end[at[j]]
        positive <- findInterval(a:(b-1),ordered_start) > findInterval(a:(b-1),ordered_end)
        stopifnot(sum(positive)==depth[j])
      }
    }
    records[[length(records)+1L]] <- data.frame(chrom=chr,name,probe=at-1L,start=x$start[at],
                 covered=depth,distance=x[[name]][at])
  }
  cat(chr,"direct checks complete\n")
}
data.table::fwrite(do.call(rbind,records),"verification/external/45f_probes.tsv.gz",sep="\t")
