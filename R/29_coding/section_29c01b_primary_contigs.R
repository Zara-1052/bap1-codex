# 29_coding/section_29c01b_primary_contigs.R
# Why did the first attempt to identify the historical RefSeq release stop?
# Unit    one original report row and one proposed merged-interval universe
# Inputs  29c01 laboratory report paths and candidate union counts
# Outputs 29_coding/tables/ initial rejected contigs and effect of the extra-interval denominator
# From research/R in mariner_env run
# Rscript 29_coding/section_29c01b_primary_contigs.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
sources <- fread(file.path(out,"h3k27me1_sources.tsv"))
fits <- fread(file.path(out,"h3k27me1_candidates.tsv"))
sources <- sources[startsWith(label,"dpa_")]

# 29c01b.1  Test the old contig assumption directly ----
# The first release included named contigs beyond chr1–chr19,
# X, Y and mitochondrial DNA. The narrower assertion failed
# before the original comparison table could be written.
reports <- lapply(sources$path,function(path)fread(path,sep="\t"))
stopifnot(all(vapply(reports,function(z)all(z$width==z$end-z$start+1L),TRUE)))
failure <- tryCatch({
  stopifnot(all(reports[[1L]]$seqnames %in% major))
  NA_character_
},error=conditionMessage)
cat("Initial test",failure,"\n")
excluded <- rbindlist(lapply(seq_along(reports),function(i) {
  report <- reports[[i]]
  stopifnot(all(startsWith(report$seqnames,"chr")))
  report[!seqnames %in% major,.(version=sources$label[i],chrom=seqnames,start,end,Fold,FDR)]
}))
print(excluded)
write_precise(excluded,file.path(out,"historical_contigs.tsv"))

# 29c01b.2  Count unmatched intervals on the same universe as the matches ----
# The old denominator counted primary contigs only but the
# match count used all sequences. Its value below is the
# implied result if the halted attempt had continued.
fits[,implied_extra:=major-exact]
fits[,corrected_extra:=components-exact]
fits[,difference:=corrected_extra-implied_extra]
stopifnot(all(fits$corrected_extra==fits$extra))
print(fits[,.(comparisons=.N,altered=sum(difference!=0),largest=max(difference)),by=bed])
write_precise(fits,file.path(out,"historical_extra_intervals.tsv"))
cat("Saved rejected contigs and all candidate denominators in",out,"\n")
