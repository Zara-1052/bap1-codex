# 97_conference/section_97cf07_syt1_browser.R
# Can we recover the signal behind the Pawr and Syt1 browser image?
# Unit: one 780 bp bin in the archived chr10 viewport, then a mean
# across tracks of one genotype. A missing sparse bin is zero in this view.
# Inputs: the laboratory Syt1 browser specification, named BigWigs and mm10.
# Outputs: tables/browser_files.tsv, browser_bins.tsv.gz, browser_tracks.tsv.gz,
# browser_scales.tsv and browser_exons.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf07_syt1_browser.R

suppressPackageStartupMessages({
    library(GenomicRanges)
    library(rtracklayer)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(org.Mm.eg.db)
    library(dplyr)
})
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
spec <- yaml::read_yaml(file.path(repos,"mariner_hi-c/poster/pub_browser/syt1_pawr_methylation.yaml"))
out <- "97_conference/tables"
data.table::setDTthreads(1L)
db <- TxDb.Mmusculus.UCSC.mm10.knownGene
shown <- c("H2AK119ub","5mC","5hmC")

# 1. Use the region in the original browser configuration. The start
# and end of a GRanges interval are inclusive. Preserve the omitted
# terminal remainder and the exact full-width midpoint.
coordinates <- strsplit(spec$region,"[:-]")[[1]]
region <- GRanges(coordinates[1],IRanges(as.integer(coordinates[2]),as.integer(coordinates[3])))
width_bp <- max(50L,as.integer(round(width(region)/1000)))
starts <- seq.int(start(region),end(region)-width_bp,by=width_bp)
bins <- GRanges(coordinates[1],IRanges(starts,width=width_bp))
positions <- data.frame(bin=seq_along(bins),start=start(bins),end=end(bins),
                        center=(start(bins)+end(bins))/2)
print(head(positions))
cat(length(bins),"bins of",width_bp,"bp, remainder",end(region)-max(end(bins)),"bp\n")

# 2. Keep track identities. The printed conference panel contains the
# three DNA and ubiquitin pairs. Read the RNA pair too for comparison
# with the other retained edition of this browser.
files <- bind_rows(lapply(spec$marks,function(mark) {
    bind_rows(lapply(c("ctrl","mut"),function(group) {
        originals <- unlist(mark[[group]],use.names=FALSE)
        data.frame(mark=mark$name,condition=group,sparse=isTRUE(mark$sparse),difference=isTRUE(mark$diff),
                   source=originals, path=file.path(repos,"sdsc",sub("^.*/sdsc/","",originals)))
    }))
})) %>% mutate(printed=mark %in% shown,bytes=file.size(path))
missing <- filter(files,!is.finite(bytes) | bytes==0)
if (nrow(missing)) {print(missing);stop("Check required BigWig paths")}
files$sha256 <- vapply(files$path,function(p) digest::digest(file=p,algo="sha256"),"")
write_precise(files,file.path(out,"browser_files.tsv"))

# 3. A sparse methylation track contains observed positions. Divide by
# covered positions within each track. In dense signal tracks, divide
# by all 780 bases, including the gaps in coverage.
summarize_track <- function(i) {
    track <- rtracklayer::import.bw(files$path[i],which=region)
    links <- findOverlaps(bins,track,ignore.strand=TRUE)
    b <- queryHits(links)
    j <- subjectHits(links)
    overlap <- pmin(end(bins)[b],end(track)[j])-pmax(start(bins)[b],start(track)[j])+1L
    stopifnot(all(overlap>0))
    mass <- rowsum(cbind(covered=overlap,sum=overlap*track$score[j]),b)
    values <- matrix(0,nrow=length(bins),ncol=2)
    values[as.integer(rownames(mass)),] <- mass
    n <- if (files$sparse[i]) values[,1] else width(bins)
    data.frame(track=i,mark=files$mark[i],condition=files$condition[i],positions,
               covered=values[,1],denominator=n,level=ifelse(n>0,values[,2]/n,0))
}
first <- which(files$mark=="5mC")[1]
example <- summarize_track(first)
print(head(example))
per_library <- bind_rows(lapply(seq_len(nrow(files)),summarize_track))
write_precise(per_library,file.path(out,"browser_bins.tsv.gz"))

# 4. Each pool supplies one value regardless of the number of covered
# CpGs. Compare with dropping empty bins as a separate sensitivity.
summary <- per_library %>% group_by(mark,condition,bin,start,end,center) %>%
    summarise(average=mean(level), available=sum(denominator>0),
              observed=if (any(denominator>0)) mean(level[denominator>0]) else NA_real_, .groups="drop")
track_limit <- function(maximum) {
    if (!is.finite(maximum) || maximum<=0) maximum <- 1
    padded <- 1.30*maximum
    unit <- 10^floor(log10(padded))
    unit * min(c(1,2,5,10)[c(1,2,5,10)>=padded/unit])
}
limits <- summary %>% group_by(mark) %>% summarise(upper=track_limit(max(average)),.groups="drop")
curves <- summary %>% tidyr::pivot_wider(names_from=condition,values_from=c(average,observed,available)) %>%
    left_join(limits,by="mark",relationship="many-to-one") %>%
    mutate(multiplier=if_else(mark %in% c("5mC","5hmC"),100,1),
           change=multiplier*(pmin(average_mut,upper)-pmin(average_ctrl,upper)),
           change_observed=multiplier*(observed_mut-observed_ctrl))
scales <- curves %>% group_by(mark,upper) %>%
    summarise(positive=max(change),negative=min(change),delta_limit=track_limit(max(abs(change))),
              empty=sum(!is.finite(change_observed)),altered=sum(abs(change_observed-change)>1e-12,na.rm=TRUE),
              .groups="drop")
print(scales)
write_precise(curves,file.path(out,"browser_tracks.tsv.gz"))
write_precise(scales,file.path(out,"browser_scales.tsv"))

# 5. The name labels cover just these two genes. Reduce overlapping
# exons across transcripts, retaining the genomic strand.
focal <- unlist(spec$focal_genes,use.names=FALSE)
ids <- AnnotationDbi::mapIds(org.Mm.eg.db,keys=focal,keytype="SYMBOL",column="ENTREZID",multiVals="first")
by_gene <- GenomicFeatures::exonsBy(db,by="gene")
exons <- bind_rows(lapply(names(ids),function(symbol) {
    e <- GenomicRanges::reduce(by_gene[[ids[[symbol]]]])
    stopifnot(all(overlapsAny(e,region)))
    data.frame(name=symbol,entrez=ids[[symbol]],strand=as.character(strand(e)),start=start(e),end=end(e))
}))
print(exons %>% group_by(name,strand) %>% summarise(left=min(start),right=max(end),exons=n(),.groups="drop"))
write_precise(exons,file.path(out,"browser_exons.tsv"))
cat("Saved each signal denominator and the paired tracks under",out,"\n")
