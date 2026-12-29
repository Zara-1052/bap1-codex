# 19_long_genes/section_19d_contact_counts.R
# How many observed and expected contacts are assigned to each long gene?
# Unit    One gene segment × map, weighted by the fraction of each bin inside it
# Inputs  19a gene and transcript coordinates, chapter 37 bin counts or the
#         retained network tables for two laboratory and two public map series
# Outputs 19_long_genes/tables/*_contacts.rds, *_counts.tsv.gz, contact_segments,
#         transcript_unions and contact_inputs
# From research/R in mariner_env run   Rscript 19_long_genes/section_19d_contact_counts.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("shared/formats.R")
source("19_long_genes/regions.R")
network <- Sys.getenv("RNA_NETWORK","37_nuclear/tables/network")
inputs <- "19_long_genes/tables"
out <- Sys.getenv("RNA_CONTACT_OUTPUT",inputs)
dir.create(out,recursive = TRUE,showWarnings = FALSE)
genes <- read_long(file.path(inputs,"genes.tsv.gz"))
transcripts <- read_long("14_perturbations/tables/long_transcripts.tsv.gz")
public <- c("d8_ctrl_m6","d8_etv1KD","d14_ctrl_NovaXP_setA","d14_etv1KD_NovaXP_setA")
additional <- c("d8_brd4KD","d8_top1-2bKD","d14_brd4KD_NovaXP_setB")
series <- list(lab100 = lab_maps,lab25 = lab_maps,public_unmasked = public,public_extended = additional)
families <- c("enh","gene")
scales <- c("balanced","raw")
numerators <- c("observed","expected","conditional")
scores <- unlist(lapply(scales,function(scale) {
  unlist(lapply(families,function(family) paste(scale,numerators,family,sep = "_")))
}))
cis <- unlist(lapply(scales,function(scale) paste0(scale,"_cis_",c("near","mid","far","long"))))
columns <- c(scores,cis,paste0(scales,"_observed_all"))
transcript_columns <- sub("_","_tx_",contact_panels,fixed = TRUE)

# 19d.1  Orient gene thirds and flanks before overlapping bins
# Assign an odd remainder to the middle third. On the minus strand reverse
# the order without shifting the genomic endpoints. The archival flanks
# leave 400–500 kb out of the outer comparison.
body <- select(genes,gid,chrom,start,end) %>% mutate(part = "body")
left <- genes$start
right <- genes$end
third <- floor(genes$length/3)
plus <- genes$strand == "+"
span <- function(part,start,end) {
  data.frame(gid = genes$gid,chrom = genes$chrom,start,end,part)
}
segments <- list(body = body)
flanks <- data.frame(label = c("100","400","1000"),lo = c(0,100000,500000),hi = c(100000,400000,1000000))
for (i in seq_len(nrow(flanks))) {
  for (direction in c("up","down")) {
    name <- paste0(direction,flanks$label[i])
    before <- if (direction == "up") plus else !plus
    segments[[name]] <- span(name,ifelse(before,left-flanks$hi[i],right+flanks$lo[i]),
                                  ifelse(before,left-flanks$lo[i],right+flanks$hi[i]))
  }
}
segments$first <- span("first",ifelse(plus,left,right-third),ifelse(plus,left+third,right))
segments$middle <- span("middle",left+third,right-third)
segments$last <- span("last",ifelse(plus,right-third,left),ifelse(plus,right,left+third))
targets <- bind_rows(segments)
stopifnot(all(targets$end > targets$start),!anyDuplicated(targets[c("gid","part")]))
print(filter(targets,gid == genes$gid[1]))
write_long(targets,file.path(out,"contact_segments.tsv.gz"))

# 19d.2  A transcript union tests whether boundaries were interpreted correctly
# Collapse touching intervals per publication panel. Every represented
# bin fraction must equal the stored source membership in chapter 37.
unions <- lapply(setNames(contact_panels,transcript_columns),function(tag) {
  tx <- filter(transcripts,group == tag,autosomal)
  union <- reduce(as_bed_ranges(tx),ignore.strand = TRUE)
  data.frame(chrom = as.character(seqnames(union)),start = start(union)-1L,end = end(union))
})
union_scores <- function(bins,step,map) {
  bind_rows(lapply(names(unions),function(label) {
    regions <- unions[[label]]
    union <- overlap_widths(regions,bins)
    membership <- Matrix::colSums(union$weights)/step
    if (any(abs(membership-bins[[label]]) > 1e-12)) {
      print(bins[which.max(abs(membership-bins[[label]])),c("chrom","start","end",label)])
      stop("Published union differs in ",map)
    }
    total <- drop(crossprod(membership,as.matrix(bins[scores])))
    bind_rows(lapply(families,function(family) {
      bind_rows(lapply(scales,function(scale) {
        values <- total[paste(scale,numerators,family,sep = "_")]
        data.frame(sample = map,source = sub("_tx_","_",label,fixed = TRUE),target = family,
           scale,covered_bp = sum(union$width),obs = values[1],unif_exp = values[2],cond_exp = values[3],
           row.names = NULL)
      }))
    }))
  }))
}

# 19d.3  Each overlap contributes fraction of a nominal contact bin
# A bin touching two genes contributes separately to both. The genomic
# support denominator retains the entire requested width outside any map.
# Lab maps within a resolution have a common coordinate grid. Recompute
# overlaps for each public map, where valid bins vary by source.
manifest <- list()
for (tag in names(series)) {
  laboratory <- startsWith(tag,"lab")
  requests <- if (laboratory) targets else body
  blocks <- controls <- list()
  first_grid <- NULL
  for (map in series[[tag]]) {
    stem <- file.path(network,tag,map)
    marker <- jsonlite::fromJSON(paste0(stem,".json"))
    step <- marker$details$bin_size
    path <- paste0(stem,if (file.exists(paste0(stem,".rds"))) ".rds" else ".parquet")
    hash <- digest::digest(file = path,algo = "sha256")
    stopifnot(marker$details$sample == map,hash == marker$bins_sha)
    wanted <- c("chrom","start","end",columns,transcript_columns)
    bins <- if (endsWith(path,".rds")) as.data.frame(readRDS(path))[wanted] else read_parquet(path,wanted)
    manifest[[length(manifest)+1L]] <- data.frame(tag,map,path,step,sha256 = hash,n_bins = nrow(bins))
    if (tag != "public_extended") controls[[map]] <- union_scores(bins,step,map)
    coordinates <- bins[c("chrom","start","end")]
    if (!laboratory || is.null(first_grid)) {
      first_grid <- coordinates
      overlap <- overlap_widths(requests,bins)
      fraction <- overlap$width/(requests$end-requests$start)
      represented <- overlap$weights/step
    } else stopifnot(identical(coordinates,first_grid))
    sums <- as.matrix(represented %*% as.matrix(bins[columns]))
    expected <- grep("_(expected|conditional)_",colnames(sums))
    stopifnot(all(is.finite(sums)),all(sums[fraction > 0,expected] > 0))
    blocks[[map]] <- data.frame(requests[c("gid","part")],sample = map,covered_bp = overlap$width,
                                frac = fraction,sums,check.names = FALSE)
    cat(tag,map,sum(requests$part == "body" & fraction >= .5),"gene bodies with at least half covered\n")
  }
  measured <- bind_rows(blocks)
  stopifnot(!anyDuplicated(measured[c("gid","sample","part")]))
  saveRDS(measured,file.path(out,paste0(tag,"_contacts.rds")))
  write_long(filter(measured,part == "body"),file.path(out,paste0(tag,"_counts.tsv.gz")),digits = 10L)
  if (length(controls)) write_long(bind_rows(controls),file.path(out,paste0(tag,"_transcript_unions.tsv")))
}
write_long(bind_rows(manifest),file.path(out,"contact_inputs.tsv"))
