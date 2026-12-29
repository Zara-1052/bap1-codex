# 29_coding/section_29c01_historical_units.R
# What was counted as a gene in the H3K27me1 figure?
# Unit    A laboratory DiffBind row or a union of RefSeq transcript spans.
# Inputs  Three laboratory result releases, four BEDs, sample sheet and Figure S5.
# Outputs 29_coding/tables/ source receipts, version counts, candidates and RefSeq members.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c01_historical_units.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
lab <- "/data2/rs_256/workdir/DPA"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
mariner <- file.path(repos,"mariner_hi-c")
versions <- c(initial="",v2="_v2",v3="_v3")
prefix <- paste0("K27me1_genebodies_Bap1",versions)
sources <- setNames(file.path(lab,"K27me1_genebodies",prefix,paste0(prefix,"_diffbind_results.txt")),names(versions))
bed <- c(original=file.path(lab,"consensus_peaksets/mm10_genebodies.bed"),
         curated=file.path(lab,"consensus_peaksets/mm10_genebodies_refseqcur.bed"),
         third=file.path(lab,"consensus_peaksets/mm10_genebodies_v3.bed"),
         coding="/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed")
figure <- Sys.glob(file.path(mariner,"figs/ai/*K27me1*.ai"))
paper <- file.path(repos,"astra-sources/research/bap1-paper.md")
samples <- file.path(lab,"samplesheets/K27me1_instance_peakonly.csv")
candidate <- file.path(lab,"diffbind_peaklist_summits_false.R")

# 29c01.1  Identify the release by its three printed counts ----
# The figure and accompanying manuscript describe 20,519 protein
# coding genes. Test each original release and chromosome rule before
# deciding which features actually met the reported FDR criterion.
stopifnot(length(figure)==1L)
paths <- c(setNames(sources,paste0("dpa_",names(sources))),bed,figS5=figure,
           unpublished=paper,samples=samples,script_candidate=candidate)
provenance <- data.table(label=names(paths),path=paths,sha=fingerprint(paths),size=file.size(paths))
write_precise(provenance,file.path(out,"h3k27me1_sources.tsv"))
text <- system2("pdftotext",c("-layout",shQuote(figure),"-"),stdout=TRUE)
for (phrase in c("20519 protein coding genes","344 sig down","458 sig up"))
  stopifnot(any(grepl(phrase,text,fixed=TRUE)))
stopifnot(any(grepl("20519 protein coding genes identified 344 loci",readLines(paper),fixed=TRUE)))

read_report <- function(file) {
  d <- fread(file,sep="\t",na.strings="NA")
  setnames(d,"seqnames","chrom")
  stopifnot(all(d$width==d$end-d$start+1L),!anyDuplicated(d,by=coordinates),
            all(startsWith(d$chrom,"chr")),all(d[FDR<.05,Fold*(Conc_mut-Conc_ctrl)>0]))
  d[,up:=FDR<.05 & Fold>0]
  d[,down:=FDR<.05 & Fold<0]
  d
}
reports <- lapply(sources,read_report)
results <- rbindlist(lapply(names(reports),function(version) {
  d <- reports[[version]]
  subsets <- list(all=rep(TRUE,nrow(d)),exclude_mito=d$chrom!="chrM",auto=d$chrom %in% autos)
  rbindlist(lapply(names(subsets),function(label) {
    z <- d[subsets[[label]]]
    data.table(version,subset=label,n=nrow(z),up=sum(z$up),down=sum(z$down),
               positive=sum(z$Fold>0),negative=sum(z$Fold<0),median=median(z$Fold))
  }))
}))
print(results)
print(results[n==20519L & up==458L & down==344L])
write_precise(results,file.path(out,"h3k27me1_versions.tsv"))

# 29c01.2  Merge transcripts ignoring strand, testing each gap rule ----
# The defining condition compares a start with the furthest prior
# end. A gap value of -1 requires at least one shared BED base.
# Zero joins abutting intervals and +1 bridges a one-base gap.
transcripts <- function(path) {
  x <- fread(path,header=FALSE,select=c(1:4,6),col.names=c(coordinates,"transcript","strand"))
  x[,prefix:=sub("_.*$","",transcript)]
  stopifnot(all(x$start<x$end),all(x$strand %in% c("+","-")),all(x$prefix %in% c("NM","NP","NR")))
  x
}
components <- function(x,gap,details=FALSE) {
  z <- copy(x)
  setorderv(z,coordinates)
  z[,previous:=shift(cummax(end)),by=chrom]
  z[,component:=cumsum(is.na(previous) | start>previous+gap)]
  if (!details) return(z[,.(chrom=chrom[1],start=start[1],end=max(end)),by=component][,!"component"])
  u <- z[,.(chrom=chrom[1],start=start[1],end=max(end),NM=sum(prefix=="NM"),
            NR=sum(prefix=="NR"),NP=sum(prefix=="NP"),n_strand=uniqueN(strand),
            n_tx=.N,n_unique=uniqueN(transcript),members=paste0(transcript,"(",strand,")",collapse=",")),
         by=component]
  u[,component:=NULL]
  u[,span:=end-start]
  u[,nr_only:=n_tx==NR]
  u[,mixed_NM_NR:=NM>0 & NR>0]
  u[,two_strands:=n_strand>1]
  u[,multi_tx:=n_unique>1]
  stopifnot(all(u$NM+u$NR+u$NP==u$n_tx))
  u
}
curated <- transcripts(bed["curated"])
unions <- components(curated,-1L,TRUE)
print(head(unions[two_strands==TRUE,.(chrom,start,end,NM,NR,members)],2))

# 29c01.3  A matching total is insufficient to identify the input ----
# Compare all three coordinate columns. Preserve the reported BED
# integers first. The inclusive-width alternative appears in 29c05.
candidates <- list()
for (name in names(bed)) {
  x <- transcripts(bed[name])
  for (gap in -1:1) {
    u <- components(x,gap)
    stopifnot(!anyDuplicated(u,by=coordinates))
    for (version in names(reports)) {
      d <- reports[[version]]
      n <- nrow(d[u,on=coordinates,nomatch=0L])
      candidates[[length(candidates)+1L]] <- data.table(version,bed=name,max_gap=gap,
          raw_tx=nrow(x),components=nrow(u),major=sum(u$chrom %in% major),
          rows=nrow(d),exact=n,missing=nrow(d)-n,extra=nrow(u)-n)
    }
  }
}
comparison <- rbindlist(candidates)
print(comparison[order(missing,extra)][1:8])
saveRDS(list(unions=unions,transcripts=curated,report=reports$v2),file.path(out,"refseq_candidates.rds"))
write_precise(comparison,file.path(out,"h3k27me1_candidates.tsv"))
cat("Saved reports and reconstructed transcript unions in",out,"\n")
