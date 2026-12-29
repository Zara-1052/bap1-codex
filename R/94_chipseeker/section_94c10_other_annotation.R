# 94_chipseeker/section_94c10_other_annotation.R
# Does the promoter contrast survive a different transcript catalogue and no feature priority?
# Unit    A tested summit window with separate gene-body and TSS overlap flags.
# Inputs  94c03 summit coordinates, GENCODE vM25 GTF on mm10.
# Outputs 94_chipseeker/tables/{gencode_vM25_check.tsv,gencode_loci.rds,
#         gencode_sites.rds,gencode_deletions.tsv}.
# From research/R on EC2 in mariner_env run
# Rscript 94_chipseeker/section_94c10_other_annotation.R

suppressPackageStartupMessages({library(data.table);library(GenomicRanges)})
source("94_chipseeker/population.R")
source("shared/intervals.R")
path <- file.path(repos,"mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
radius <- 1000L
input <- subset(read_summary("region_sets.tsv"),geometry %in% c("lab_summit","window401"))
# 1. Keep each transcript start once. Use the rightmost genomic base
# of a reverse-strand transcript. Preserve all gene intervals separately,
# including transcripts whose TSS lies inside another gene.
gtf <- fread(path,sep="\t",header=FALSE,skip=5L,quote="",select=c(1,3,4,5,7),
             col.names=c("chrom","feature","first","last","strand"))
d <- gtf[chrom %in% primary & feature %in% c("gene","transcript")]
d[,start:=first-1L]
stopifnot(all(d$strand %in% c("+","-")),all(d$last>d$start))
genes <- d[feature=="gene",.(chrom,start,end=last)]
tx <- d[feature=="transcript",.(chrom,start=ifelse(strand=="+",start,last-1L))]
tx[,end:=start+1L]
starts <- unique(tx)
saveRDS(list(genes=genes,tss=starts),file.path(table_dir,"gencode_loci.rds"))
cat(nrow(genes),"gene intervals and",nrow(starts),"unique transcript starts\n")
gene_ranges <- as_bed_ranges(genes)
tss_ranges <- as_bed_ranges(starts)

# 2. A TSS near any part of the summit interval qualifies. A gene
# overlap is a separate flag, so one window can satisfy both tests.
# The intergenic category requires neither of the first two.
label_sites <- function(id) {
  x <- readRDS(file.path(region_dir,paste0(id,".rds")))
  x <- x[x$chr %in% primary,c("gen","label","row","cls","geometry","chr","start","end")]
  bed <- data.frame(chrom=x$chr,start=x$start-1L,end=x$end)
  expanded <- transform(bed,start=start-radius,end=end+radius)
  x$tss1kb <- as.integer(overlapsAny(as_bed_ranges(expanded),tss_ranges))
  x$genic <- as.integer(overlapsAny(as_bed_ranges(bed),gene_ranges))
  x$intergenic <- as.integer(x$tss1kb==0L & x$genic==0L)
  x
}
sites <- setNames(lapply(input$id,label_sites),input$id)
example <- sites[["B_adult_H2AK119ub_lab_summit"]]
print(with(example,table(cls,tss1kb,genic)))
saveRDS(sites,file.path(table_dir,"gencode_sites.rds"))

# 3. Omit the same chromosome from both compared classes. Retain
# missing shares where the earlier run has no losses.
compare <- function(d,flag) {
  n <- table(factor(d$cls,states),d$chr)
  k <- table(factor(d$cls[d[[flag]]==1L],states),factor(d$chr[d[[flag]]==1L],colnames(n)))
  total <- rowSums(n)
  hits <- rowSums(k)
  proportions <- hits/total
  omitted <- (hits-k)/(total-n)
  rec <- data.frame(gen=d$gen[1],label=d$label[1],flag)
  for (state in states) {
    rec[[paste0("n_",state)]] <- total[[state]]
    rec[[paste0("k_",state)]] <- hits[[state]]
    rec[[paste0("share_",state)]] <- proportions[[state]]
  }
  draws <- list()
  for (pair in list(c("down","invariant"),c("up","invariant"),c("down","up"))) {
    name <- paste(pair,collapse="_minus_")
    value <- proportions[[pair[1]]]-proportions[[pair[2]]]
    deleted <- omitted[pair[1],]-omitted[pair[2],]
    bounds <- chrom_interval(value,deleted)
    rec[paste0(name,c("","_lo","_hi"))] <- as.list(bounds)
    draws[[name]] <- data.frame(gen=d$gen[1],label=d$label[1],flag,contrast=name,
                                    as.data.frame(t(deleted)))
  }
  list(result=rec,draws=do.call(rbind,draws))
}
print(compare(example,"tss1kb")$result)
results <- list()
for (id in names(sites)) for (flag in c("tss1kb","intergenic","genic"))
  results[[paste(id,flag)]] <- compare(sites[[id]],flag)
estimates <- rbindlist(lapply(results,"[[","result"))
draws <- rbindlist(lapply(results,"[[","draws"),use.names=TRUE,fill=TRUE)
print(estimates[flag=="tss1kb",.(gen,label,share_down,share_invariant,share_up)])
write_precise(estimates,file.path(table_dir,"gencode_vM25_check.tsv"))
write_precise(draws,file.path(table_dir,"gencode_deletions.tsv"))
cat("Saved all",length(sites),"assay versions and three independent feature comparisons in",table_dir,"\n")
