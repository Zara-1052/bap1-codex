# 80_discordance/section_80a_regional_DNA.R
# In a 25 kb bin, can a change in total modified CG be separated from a change in composition?
# Unit: the average of CpG percentages within one genomic bin in one DNA pool.
# Inputs: 01b and c common sites and integer calls, 45a pool and tile summaries.
# Outputs: 80_discordance/tables/{regional_CG.rds,regional_support.tsv,example_CG.tsv}
# Working directory: research/R
# Rscript 80_discordance/section_80a_regional_DNA.R

source("38_gene_contacts/sites.R")
source("shared/precision.R")
tables <- "80_discordance/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
pools <- read.delim("45_acquisition/tables/libraries.tsv")
expected <- read.delim("45_acquisition/tables/tiles.tsv")
width <- 25000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(all(pools$offset==0:15),all(pools$stage==rep(c("P12","adult"),each=8)),
          all(pools$condition==rep(rep(c("control","mutant"),each=4),2)))

# 1. Use the same definition as the within-gene comparison in 38.
# A reference C must have an observed fraction and positive depth in
# each of sixteen pools. T includes untyped modified observations.
# At a given site divide M, H and T separately by T + unmodified C.
bin_dna <- function(chr) {
  x <- common_calls(chr)
  stopifnot(identical(dimnames(x$counts)[[2]],pools$sample_id),
        length(x$pos)==expected$dyads[expected$chrom==chr])
  bin <- x$pos %/% width
  # The last reference CpG fixes the last bin, not the last call.
  size <- tail(x$ref,1) %/% width+1L
  count <- tabulate(bin+1L,nbins=size)
  values <- data.frame(chrom=chr,start=(seq_len(size)-1L)*width,exact_n=count)

  # 2. Every eligible position has equal weight. High sequencing
  # depth increases precision without increasing a CpG's weight.
  # Empty reference bins carry a missing measurement.
  for (pool in seq_len(nrow(pools))) {
    observed <- x$counts[,pool,c("M","H","T")]
    fractions <- 100*observed/x$depth[,pool]
    sums <- rowsum(fractions,bin,reorder=FALSE)
    occupied <- which(count>0L)
    stopifnot(all(as.integer(rownames(sums))==occupied-1L))
    for (key in colnames(fractions)) {
      mean <- rep(NA_real_,size)
      mean[occupied] <- sums[,key]/count[occupied]
      values[[paste0(key,pool-1L)]] <- mean
    }
    if (chr=="chr1" && pool==9L) {
      k <- which(count>=10L)[1]
      idx <- which(bin==k-1L)
      example <- data.frame(chrom=chr,pos=x$pos[idx],start=values$start[k],
             library=pools$sample_id[pool],x$counts[idx,pool, ],depth=x$depth[idx,pool],
             untyped=observed[idx,"T"]-observed[idx,"M"]-observed[idx,"H"],
             M_pct=fractions[idx,"M"],H_pct=fractions[idx,"H"],T_pct=fractions[idx,"T"])
      print(head(example))
      print(values[k,c("start","exact_n","M8","H8","T8")])
      write_precise(example,file.path(tables,"example_CG.tsv"))
    }
  }
  cat(chr,nrow(values),"bins and",sum(count),"shared dyads\n")
  values
}
chromosomes <- parallel::mclapply(autosomes,bin_dna,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(chromosomes,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",chromosomes[[bad[1]]])
measured <- rbindlist(chromosomes)
stopifnot(!anyDuplicated(measured,by=c("chrom","start")))
support <- measured[,.(bins=.N,dyads=sum(exact_n),absent=sum(exact_n==0L),
                        ten_or_more=sum(exact_n>=10L)),by=chrom]
print(support)
saveRDS(measured,file.path(tables,"regional_CG.rds"))
write_precise(support,file.path(tables,"regional_support.tsv"))
cat("Regional measurements in",tables,"\n")
