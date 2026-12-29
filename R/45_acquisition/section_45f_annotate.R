# 45_acquisition/section_45f_annotate.R
# Which apparent distal windows are near another start, exon, island or repeat?
# Unit: a clean 500 bp tile with ≥5 CpGs, or a selected 46a summit.
# Inputs: GENCODE vM25, UCSC RefSeq, RepeatMasker, CpG island tables,
# 03a gene and island sets, 45a tiles, 45e CAGE, 46a summits.
# Outputs: 45_acquisition/annotations/chr*.rds, tables/{summit_context,
# gene,transcript,refseq}.rds, annotation_qc.tsv and annotations.tsv.
# Working directory: research/R
# Rscript 45_acquisition/section_45f_annotate.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/annotation_intervals.R")
source("45_acquisition/trajectories.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
out <- "45_acquisition/annotations"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(2L)
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition")
gtf <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
summits <- readRDS("46_ring_dna/tables/peaks.rds")
cage <- readRDS(file.path(tables,"cage.rds"))
repeat_classes <- c("LINE","LTR","SINE","DNA","Simple_repeat","Satellite")
keep_coverage <- c("repeats",repeat_classes,"exon","all_body","coding_body","island","island_unmasked")

# 1. Keep every transcript start and exon, including noncoding genes.
# GTF starts are one based. The end of a minus-strand feature contains
# its first transcribed base, end-1 after conversion.
gtf_rows <- function(feature) {
  g <- rtracklayer::import(gtf,format="gtf",feature.type=feature)
  d <- data.frame(chrom=as.character(GenomeInfoDb::seqnames(g)),
                  start=BiocGenerics::start(g)-1L,end=BiocGenerics::end(g))
  if (feature=="exon") return(distinct(filter(d,chrom %in% autosomes)))
  d$strand <- as.character(BiocGenerics::strand(g))
  d$feature <- feature
  d$gene_id <- g$gene_id
  d$type <- g$gene_type
  d$name <- g$gene_name
  d$transcript_id <- if (feature=="gene") NA_character_ else g$transcript_id
  d %>% filter(chrom %in% autosomes) %>% mutate(tss=if_else(strand=="+",start,end-1L))
}
gene <- gtf_rows("gene")
transcript <- gtf_rows("transcript")
exon <- gtf_rows("exon")
stopifnot(!anyDuplicated(gene$gene_id),!anyDuplicated(transcript$transcript_id))
coding <- filter(gene,type=="protein_coding")
previous <- data.table::fread("03_regions/tables/genes.tsv.gz",data.table=FALSE)
matched <- inner_join(coding,previous,by=c("chrom","start","end","strand","gene_id","tss"),
                      relationship="one-to-one")
stopifnot(nrow(matched)==nrow(coding),nrow(matched)==nrow(previous))
cat("Checked",nrow(coding),"coding gene IDs,",nrow(transcript),"transcripts and",nrow(exon),"unique exons\n")

# 2. Use the SQL field names rather than assuming column numbers. Preserve
# RefSeq identifiers, names and the two independent island calls.
read_ucsc <- function(name, fields) {
  sql <- readLines(file.path(input,paste0(name,".sql")),warn=FALSE)
  columns <- sub("^  \\x60([^\\x60]+)\\x60 .*","\\1",grep("^  \\x60",sql,value=TRUE,perl=TRUE),perl=TRUE)
  at <- match(fields,columns)
  if (anyNA(at)) stop("Missing ",fields[which(is.na(at))[1]]," in ",name)
  data.table::fread(file.path(input,paste0(name,".txt.gz")),sep="\t",header=FALSE,select=at,
                    col.names=fields,data.table=FALSE,na.strings=NULL,quote="")
}
ref <- read_ucsc("ncbiRefSeq",c("name","chrom","strand","txStart","txEnd","name2"))
refseq <- ref %>% filter(chrom %in% autosomes) %>% mutate(tss=if_else(strand=="+",txStart,txEnd-1L))
repeats <- read_ucsc("rmsk",c("genoName","genoStart","genoEnd","repClass"))
repeat_sites <- repeats %>% rename(chrom=genoName,start=genoStart,end=genoEnd) %>% filter(chrom %in% autosomes)
island <- read_ucsc("cpgIslandExt",c("chrom","chromStart","chromEnd","length"))
unmasked <- read_ucsc("cpgIslandExtUnmasked",c("chrom","chromStart","chromEnd","length"))
island_regions <- function(x) {
  stopifnot(all(x$chromEnd-x$chromStart==x$length))
  x %>% filter(chrom %in% autosomes) %>% transmute(chrom,start=chromStart,end=chromEnd)
}
sources <- c(ncbiRefSeq=nrow(ref),cpgIslandExt=nrow(island),cpgIslandExtUnmasked=nrow(unmasked),rmsk=nrow(repeats))
files <- c(paste0(names(sources),".sql"),paste0(names(sources),".txt.gz"),"mm10.cage_peak.bb")
paths <- file.path(input,files)
sha <- function(path) if (file.exists(path)) digest::digest(file=path,algo="sha256") else NA_character_
receipt <- data.frame(file=files,sha256=vapply(paths,sha,""),bytes=file.size(paths),
                      rows=c(rep(NA,4),sources,NA),row.names=NULL)
write_precise(receipt,file.path(tables,"annotations.tsv"))
for (name in c("gene","transcript","refseq")) saveRDS(get(name),file.path(tables,paste0(name,".rds")))

# 3. A listed cerebellum peak at ≥1 TPM is positive evidence for a start.
# Require two listed positive libraries at the same stage for the embryo
# and young subsets. The late subset uses both N30 and adult samples.
point <- function(x) data.frame(chrom=x$chrom,start=x$tss,end=x$tss+1L)
coords <- c("chrom","start","end")
embryo <- grep("^whole_E.*_above1$",names(cage),value=TRUE)
young <- grep("^whole_N0.*_above1$",names(cage),value=TRUE)
stopifnot(length(embryo)==8L,length(young)==4L)
annotations <- list(gene_start=point(gene),coding_start=point(coding),transcript_start=point(transcript),
    refseq_start=point(refseq),curated_start=point(filter(refseq,grepl("^(NM_|NR_)",name))),
    coding_body=coding[coords],all_body=gene[coords],exon=exon,cage=cage[coords],
    cage_cerebellum=cage[cage$positive,coords],cage_embryo=cage[rowSums(cage[embryo]>=2)>0,coords],
    cage_young=cage[rowSums(cage[young]>=2)>0,coords],
    cage_late=cage[which(cage$whole_N30_max>=1 & cage$whole_adult_max>=1),coords],
    repeats=repeat_sites[coords])
for (name in repeat_classes) annotations[[name]] <- repeat_sites[repeat_sites$repClass==name,coords]
annotations$island_lab <- data.table::fread("03_regions/tables/islands.tsv.gz",data.table=FALSE)[coords]
annotations$island <- island_regions(island)
annotations$island_unmasked <- island_regions(unmasked)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[autosomes]
for (name in names(annotations)) {
  x <- annotations[[name]]
  stopifnot(all(x$chrom %in% autosomes),all(x$start>=0 & x$end>x$start & x$end<=sizes[x$chrom]))
  cat(name,nrow(x),"ranges\n")
}
by_chromosome <- lapply(annotations,function(x) split(x[c("start","end")],x$chrom))

# 4. Use the center-to-nearest-base distance even when some other part
# of the same tile touches the feature. Count covered bases after merging.
annotate_positions <- function(chr) {
  tiles <- read_500(chr)
  grid <- tiles %>% filter(clean,n>=5L) %>% transmute(chrom,start,end,center=start+250L,index=-1L)
  i <- which(summits$chrom==chr)
  peak <- data.frame(chrom=chr,start=summits$center[i]-250L,end=summits$center[i]+250L,
                     center=summits$center[i],index=i-1L)
  x <- bind_rows(grid,peak)
  totals <- list()
  for (name in names(annotations)) {
    z <- by_chromosome[[name]][[chr]]
    if (is.null(z)) z <- data.frame(start=integer(),end=integer())
    metric <- annotation_distance(x$start,x$end,z)
    x[[name]] <- metric$distance
    if (name %in% keep_coverage) x[[paste0(name,"_bp")]] <- metric$covered
    totals[[name]] <- data.frame(chrom=chr,name,n_reference=nrow(z),
        n_center=sum(metric$distance==0),n_overlap=sum(metric$covered>0))
  }
  x$any_tss <- pmin(x$transcript_start,x$refseq_start,x$gene_start,x$cage)
  stopifnot(all(x$any_tss>=0),all(x$transcript_start<=x$gene_start))
  saveRDS(select(x[seq_len(nrow(grid)), ],-index),file.path(out,paste0(chr,".rds")))
  cat(chr,nrow(grid),"tiles and",length(i),"summits\n")
  list(summits=x[nrow(grid)+seq_along(i), ],qc=bind_rows(totals))
}
results <- parallel::mclapply(autosomes,annotate_positions,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(results,is.list,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",results[[failed[1]]])
context <- bind_rows(lapply(results,"[[","summits")) %>% arrange(index)
stopifnot(all(context$index==seq_len(nrow(summits))-1L),all(context$chrom==summits$chrom),
   all(context$center==summits$center),all(context$gene_start==summits$tss_dist),
   all(context$coding_start==summits$tss_dist_coding))
saveRDS(context,file.path(tables,"summit_context.rds"))
write_precise(bind_rows(lapply(results,"[[","qc")),file.path(tables,"annotation_qc.tsv"))
cat("Saved fixed-window and summit annotations in",out,"and",tables,"\n")
