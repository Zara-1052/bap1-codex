# 29_sides/section_29s01_paired_flanks.R
# Which summits have six intact flanks and a complete set of H3K36me2 measurements?
# Unit    one left or right segment of 2, 8 or 40 kb beside the summit tile
# Inputs  29i03–04, 29j01 regional panel, 03b laboratory tiles, original mm10 FASTA
# Outputs 29_sides/tables/ eligibility, GC and CpG fractions, 12 H3K36me2 tracks and paired differences
# From research/R in mariner_env run
# Rscript 29_sides/section_29s01_paired_flanks.R

library(data.table)
setDTthreads(1L)
source("29_sides/flank_panels.R")
out <- side_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")

# 29s01.1  Keep exactly the same sites at every distance ----
# The developmental comparison in 29i could use partial support.
# Here any missing tile on either side costs the whole summit.
cohort <- regional_sites("primary",bands)
raw <- region_data(cohort,lab_tracks,bands)
support <- cohort[,.(landmark,chrom,center,held)]
for (band in bands) for (side in directions) {
  y <- raw[[band]][[side]]
  width <- diff(tile_offsets(band,side))
  support[,(paste(band,side,sep="_")):=y$valid & y$tiles==width]
}
support[,admit:=Reduce("&",.SD),.SDcols=5:10]
excluded <- support[admit==FALSE]
d <- cohort[support$admit]
cat(nrow(d),"of",nrow(cohort),"summits have all six flanks\n")
print(head(excluded,3L))
stopifnot(nrow(d)>.9*nrow(cohort))
write_precise(support,file.path(out,"eligibility.tsv.gz"))

# 29s01.2  Measure all six pairs on each side directly ----
# The grid used five pairs. A sixth, previously set aside, is needed
# for sex-balanced two-pair selection, baseline and validation groups.
# Each 1 kb tile contributes once to the average, including zeros.
k36 <- setNames(lapply(bands,function(band) {
  array(NA_real_,dim=c(nrow(d),2L,12L),dimnames=list(d$landmark,directions,k36_ids))
}),bands)
sequence <- d[,.(landmark)]
for (chr in autos) {
  i <- which(d$chrom==chr)
  tiles <- as.data.table(read_tiles(chr))
  stopifnot(all(tiles$start==(seq_len(nrow(tiles))-1L)*1000L))
  prefix <- tile_prefix(as.matrix(tiles[,..k36_ids]))
  for (band in bands) for (side in directions) {
    offset <- tile_offsets(band,side)
    first <- d$tile[i]+offset[1L]
    after <- d$tile[i]+offset[2L]
    stopifnot(min(first)>=0L,max(after)<=nrow(tiles))
    k36[[band]][i,side,] <- (prefix[after+1L,]-prefix[first+1L,])/diff(offset)

    # 29s01.3  Count CpGs entirely contained in this segment ----
    # A CG spanning two internal tiles counts once. A C at the last
    # base whose G is outside the interval does not count here. Keep
    # both densities per base, including C and G in the GC numerator.
    span <- GenomicRanges::GRanges(chr,IRanges::IRanges(first*1000L+1L,after*1000L))
    bases <- Rsamtools::scanFa(genome,param=span)
    width <- diff(offset)*1000L
    stopifnot(all(Biostrings::width(bases)==width),!any(Biostrings::letterFrequency(bases,"N")))
    gc <- as.numeric(Biostrings::letterFrequency(bases,"GC"))/width
    cg <- Biostrings::vcountPattern("CG",bases,fixed=TRUE)/width
    sequence[i,(paste(band,side,c("gc","cg"),sep="_")):=list(gc,cg)]
    if (side=="right") d[i,(side_field(band,c("gc","cg"))):=list(
       sequence[[paste(band,"right","gc",sep="_")]][i]-sequence[[paste(band,"left","gc",sep="_")]][i],
       sequence[[paste(band,"right","cg",sep="_")]][i]-sequence[[paste(band,"left","cg",sep="_")]][i])]
  }
  cat(chr,length(i),"paired loci\n")
}
for (band in bands) for (side in directions) {
  common <- intersect(k36_ids,lab_tracks)
  other <- raw[[band]][[side]]$value[support$admit,common]
  stopifnot(length(common)==10L,all(abs(k36[[band]][,side,common]-other)<=1e-6+1e-5*abs(other)))
}
saveRDS(k36,file.path(out,"k36_panels.rds"))
write_precise(sequence,file.path(out,"composition.tsv.gz"))

# 29s01.4  Keep every right-minus-left measurement used for interpretation ----
variables <- unique(c(local_fields,early_fields,"P7","P21","P21mP7","me3_d","e_me3_d"))
show <- c("landmark","chrom","center","held",unlist(lapply(bands,side_field,name=variables)))
show <- sort(show,method="radix")
measures <- d[,..show]
stopifnot(!anyNA(measures),identical(d$landmark,rownames(k36$inner)))
print(measures[1:3,.(landmark,outer_side_gc,outer_side_cg,outer_side_me3_d)])
write_precise(measures,file.path(out,"side_measures.tsv.gz"))
cat("Saved",nrow(measures),"paired measurements in",out,"\n")
