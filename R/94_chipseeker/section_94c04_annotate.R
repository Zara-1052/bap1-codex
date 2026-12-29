# 94_chipseeker/section_94c04_annotate.R
# Which promoter definition and peak geometry reproduce the workbook annotations?
# Unit    A single submitted, one-based interval and promoter window.
# Inputs  94c03 region_sets.tsv and all 36 region files. ChIPseeker
#         1.42.1 and TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0.
# Outputs 94_chipseeker/annotation/<region set>_<window>.rds, retaining absent IDs.
# From research/R on EC2 in mariner_env with astra-R run
# Rscript 94_chipseeker/section_94c04_annotate.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(ChIPseeker)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
source("94_chipseeker/annotation_files.R")
sets <- read_summary("region_sets.tsv")
db <- TxDb.Mmusculus.UCSC.mm10.knownGene
packages <- c("ChIPseeker","TxDb.Mmusculus.UCSC.mm10.knownGene")
print(vapply(packages,function(name) as.character(packageVersion(name)),""))
# Leave unset to annotate every collection. To rerun a single set use
# an id from region_sets.tsv. A comma separates multiple requested ids.
selection <- Sys.getenv("ANNOTATION_SETS","")
if (nzchar(selection)) {
  requested <- strsplit(selection,",",fixed=TRUE)[[1]]
  stopifnot(all(requested %in% sets$id))
  sets <- sets[sets$id %in% requested,]
}

# 1. The rule labels one peak according to feature priority, using a
# transcript start and the specified symmetric promoter distance.
# Work on one complete release and geometry at a time. A repeated
# window can represent several tests, so join by submitted uid.
annotate_regions <- function(d,tss) {
  gr <- GRanges(d$chr,IRanges(d$start,d$end),uid=d$uid)
  result <- suppressMessages(ChIPseeker::annotatePeak(gr,tssRegion=c(-tss,tss),
                      level="transcript",TxDb=db,verbose=FALSE))
  raw <- as.data.frame(result)
  i <- match(raw$uid,d$uid)
  stopifnot(!anyNA(i),!anyDuplicated(i),all(raw$start==d$start[i]),
            all(raw$end==d$end[i]),all(as.character(raw$seqnames)==d$chr[i]))
  out <- data.frame(uid=raw$uid,tss,annotation=as.character(raw$annotation),
                    distanceToTSS=raw$distanceToTSS,geneId=as.character(raw$geneId))
  missing <- d[!d$uid %in% out$uid,]
  list(rows=out,omitted=missing)
}
example <- readRDS(file.path(region_dir,paste0(sets$id[1],".rds")))
first <- annotate_regions(example,windows[1])
print(head(first$rows))
print(head(first$omitted))
print(table(startsWith(first$rows$annotation,"Promoter")))

# 2. Recalculate at both 1 kb and 3 kb. Preserve the released Fold
# even in a replacement window. The placement changes the annotation,
# never the underlying differential test.
for (id in sets$id) {
  d <- readRDS(file.path(region_dir,paste0(id,".rds")))
  for (tss in windows) {
    labels <- if (id==sets$id[1] && tss==windows[1]) first else annotate_regions(d,tss)
    stopifnot(nrow(labels$rows)+nrow(labels$omitted)==nrow(d))
    dest <- file.path(annotation_dir,paste0(id,"_",tss,".rds"))
    saveRDS(labels,dest)
    cat(format(Sys.time()),id,tss,"bp,",nrow(labels$rows),"of",nrow(d),"returned. Saved",dest,"\n")
    invisible(gc())
  }
}
print(sessionInfo())
