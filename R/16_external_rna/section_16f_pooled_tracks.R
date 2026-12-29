# 16_external_rna/section_16f_pooled_tracks.R
# Do pooled public RNA signals measure entire genes or selected transcripts?
# Unit    A gene or published transcript crossed with a genomic feature
# Inputs  16b gene intervals, 14a/e transcripts, M11 GTF, GSE339044 SOFT,
#         archived track areas and covered lengths, optional original BigWigs
# Outputs 16_external_rna/tables/m11_selected_transcript_intervals.tsv.gz,
#         track_sources.tsv and coverage/*.rds
# From research/R in mariner_env run   Rscript 16_external_rna/section_16f_pooled_tracks.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("shared/formats.R")
source("16_external_rna/track_integrals.R")
out <- "16_external_rna/tables"
coverage <- "16_external_rna/coverage"
dir.create(coverage,recursive = TRUE,showWarnings = FALSE)
panels <- "14_perturbations/tables"
data_dir <- "/data2/codex/work/downloads/perturbation_rna"
source_dir <- "../investigations/perturbation_rna/results"
series <- "/data2/codex/work/downloads/nuclear/GSE339044_family.soft.gz"
gtf <- file.path(data_dir,"gencode.vM11.annotation.gtf.gz")
sha256 <- function(path) digest::digest(file = path,algo = "sha256")
stopifnot(sha256(gtf) == "745a97f681f10939db87f4eeb2460b04307fd34268652fff38414c299d8c8e54")

# 16f.1  Define two coordinate systems on the same mm10 assembly
# The first uses whole M10 genes. The second uses only transcripts that
# appear in the M11 publication, retaining terminal boundaries by transcript.
gene_regions <- read.delim(file.path(out,"coverage_intervals.tsv.gz"))
published <- read.delim(file.path(panels,"perturbed_transcripts.tsv.gz"),quote = "")
normal <- read.delim(file.path(panels,"zhao_published_normal_transcripts.tsv.gz"),quote = "")
required <- union(published$tx,normal$tx)
gtf_rows <- function(path) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  rows <- list()
  repeat {
    lines <- readLines(stream,50000L)
    if (!length(lines)) break
    keep <- grepl("\t(transcript|exon)\t",lines) & grepl('transcript_id "',lines,fixed = TRUE)
    if (!any(keep)) next
    text <- lines[keep]
    id <- sub('.*transcript_id "([^."]+).*','\\1',text,perl = TRUE)
    use <- id %in% required
    if (!any(use)) next
    values <- data.table::fread(text = paste0(paste(text[use],collapse = "\n"),"\n"),
                      header = FALSE,sep = "\t",quote = "",select = c(1L,3L,4L,5L),
                      data.table = FALSE,nThread = 1)
    rows[[length(rows)+1L]] <- data.frame(tx = id[use],chrom = values[[1]],type = values[[2]],
                                          start = values[[3]]-1L,end = values[[4]])
  }
  bind_rows(rows)
}
m11 <- gtf_rows(gtf)
spans <- m11 %>% filter(type == "transcript") %>% add_count(tx,name = "copies")
ambiguous <- filter(spans,copies > 1L)
unique_spans <- filter(spans,copies == 1L,startsWith(chrom,"chr"))
absent <- setdiff(required,spans$tx)
excluded <- data.frame(tx = setdiff(required,unique_spans$tx)) %>%
  mutate(reason = ifelse(tx %in% absent,"absent",ifelse(tx %in% ambiguous$tx,"duplicate","non-chromosome")))
readr::write_tsv(excluded,file.path(out,"m11_transcript_exclusions.tsv"))
cat(length(required),"transcripts,",n_distinct(ambiguous$tx),"duplicates,",
    length(absent),"absent,",nrow(unique_spans),"eligible\n")

# 16f.2  Merge each transcript's own exons before computing the complement
exons <- m11 %>% filter(type == "exon",tx %in% unique_spans$tx)
parent <- match(exons$tx,unique_spans$tx)
exon_union <- reduce(split(IRanges(exons$start+1L,exons$end),factor(parent,levels = seq_len(nrow(unique_spans)))))
introns <- gaps(exon_union,start = unique_spans$start+1L,end = unique_spans$end)
stopifnot(all(elementNROWS(exon_union) > 0L),
          all(sum(width(exon_union))+sum(width(introns)) == unique_spans$end-unique_spans$start))
segments <- function(ranges,label) {
  parent <- rep(seq_along(ranges),elementNROWS(ranges))
  x <- unlist(ranges,use.names = FALSE)
  data.frame(parent,start = start(x)-1L,end = end(x),feature = label)
}
transcript_regions <- bind_rows(
  transmute(unique_spans,parent = row_number(),start,end,feature = "transcript_span"),
  segments(exon_union,"transcript_exons"),segments(introns,"transcript_introns")) %>%
  arrange(parent) %>% transmute(gene_id = unique_spans$tx[parent],chrom = unique_spans$chrom[parent],
                                start,end,feature)
print(head(transcript_regions))
readr::write_tsv(transcript_regions,file.path(out,"m11_selected_transcript_intervals.tsv.gz"),num_threads = 1)

# 16f.3  Reconcile each library-independent track with its GEO source
# No pooling weights or editable raw BigWigs were retained. Read the earliest
# surviving summed area and covered length. Rebuild every genomic denominator
# from the intervals above and divide by total bp, including uncovered bases.
geo <- gzfile(series,"rt")
soft <- readLines(geo)
close(geo)
links <- grep("^!Series_supplementary_file = .*RNAseq_(FANS|TRAP).*\\.bigwig$",soft,value = TRUE)
urls <- sub("^.* = ftp:","https:",links)
labels <- c(ctrl_1 = "FANS_IVEd8_ctrl_1",ctrl_2 = "FANS_IVEd8_ctrl_2",ctrl_3 = "FANS_IVEd8_ctrl_3",
            etv1 = "FANS_IVEd8_etv1-sg1-2",top1_2b = "FANS_IVEd8_top1_2b-sg1-2",slc8a1 = "FANS_IVEd8_slc8a1-eKD",
            ctrl = "TRAP_IVEd8_ctrl",brd4 = "TRAP_IVEd8_brd4-sg1-2",
            d4 = "TRAP_CD1-IVEd4_ctrl",d8 = "TRAP_CD1-IVEd8_ctrl")
load_areas <- function(label,kind,regions,denominators) {
  filename <- paste0("GSE339044_RNAseq_",labels[[label]])
  source <- if (kind == "gene") "coverage" else "coverage_transcript"
  folder <- file.path(source_dir,source)
  marker <- jsonlite::fromJSON(file.path(folder,paste0(filename,".json")))
  original <- file.path(data_dir,paste0(filename,".bigwig"))
  matched <- urls[basename(urls) == basename(original)]
  stopifnot(length(matched) == 1L,marker$source == matched)
  if (file.exists(original)) {
    stopifnot(sha256(original) == marker$sha256)
    integral <- integrate_track(original,regions)
    readr::write_tsv(integral$diagnostic,file.path(coverage,paste0(kind,"_",label,"_checks.tsv")))
    supplied <- integral$values
    origin <- "local BigWig"
  } else {
    path <- file.path(folder,paste0(filename,".tsv.gz"))
    stopifnot(sha256(path) == marker$result_sha256)
    supplied <- data.table::fread(path,select = c("gene_id","feature","area","covered","length"),
                                  data.table = FALSE,nThread = 1)
    origin <- "retained area"
  }
  merged <- inner_join(denominators,supplied,by = c("gene_id","feature"),relationship = "one-to-one")
  stopifnot(nrow(merged) == nrow(supplied),nrow(merged) == nrow(denominators),
            all(merged$length == merged$bp),all(merged$covered <= merged$bp),
            all(merged$covered >= 0),all(is.finite(merged$area)),all(merged$area >= 0))
  track <- merged %>% transmute(gene_id,feature,area,covered,length = bp,mean_signal = area/bp)
  saveRDS(track,file.path(coverage,paste0(kind,"_",label,".rds")))
  cat(kind,label,origin,nrow(track),"feature measurements\n")
  data.frame(kind,label,filename,source = matched,track_sha256 = marker$sha256,
             area_sha256 = marker$result_sha256,origin,n = nrow(track),gaps = sum(track$covered < track$length))
}
measure_tracks <- function(kind,regions,keys) {
  denominators <- regions %>% group_by(gene_id,feature) %>%
    summarise(bp = sum(end-start),.groups = "drop")
  bind_rows(lapply(keys,load_areas,kind = kind,regions = regions,denominators = denominators))
}
gene_tracks <- measure_tracks("gene",gene_regions,names(labels))
tx_tracks <- measure_tracks("transcript",transcript_regions,setdiff(names(labels),c("ctrl_3","slc8a1")))
sources <- bind_rows(gene_tracks,tx_tracks)
stopifnot(all(tx_tracks$track_sha256 == gene_tracks$track_sha256[match(tx_tracks$label,gene_tracks$label)]))
readr::write_tsv(sources,file.path(out,"track_sources.tsv"))
cat("Saved",sum(sources$n),"measurements in",coverage,"\n")
