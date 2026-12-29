# 65_gst_genes/section_65gg24_cac_recount.R
# Does an independent sequence query recover the pooled change at each selected peak?
# Unit    The modified base of a possible CAC on either strand, then a GST window.
# Inputs  65gg23 actual selected windows, indexed mm10 and two pooled non-CG BigWigs.
# Outputs 65_gst_genes/tables/{sites.tsv.gz,cac_positions.tsv.gz}.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_genes/section_65gg24_cac_recount.R

suppressPackageStartupMessages({
  library(Rsamtools)
  library(Biostrings)
  library(data.table)
})
source("65_gst_genes/gene_inputs.R")
d <- query_genes("verification_sample.tsv.gz")
genome <- file.path(work,"reference_data/mm10.fa")
root <- file.path(repositories,"new/noncg-combined")
paths <- c(ctrl=file.path(root,"nonCG_ctrl.bw"),mut=file.path(root,"nonCG_mut.bw"))
bigwig <- reticulate::import("pyBigWig",convert=FALSE)
example <- 1L

# 1. Include two neighboring bases on either side. A forward CAC owns
# its first base. A genomic GTG owns its third base on the reverse
# strand. The two following bases can extend outside the GST test.
# BED [s-2,e+2) becomes the closed range [s-1,e+2] for scanFa.
request <- GRanges(d$chrom,IRanges(d$start-1L,d$end+2L))
sequence <- scanFa(genome,request)
stopifnot(all(width(sequence)==d$width+4L))
forward <- start(vmatchPattern("CAC",sequence))-2L
reverse <- start(vmatchPattern("GTG",sequence))
# Include either base of a CpG at the edge. The extra base on each
# side permits exactly those CG words that touch the window.
cg <- vcountPattern("CG",subseq(sequence,start=2L,end=width(sequence)-1L))
stopifnot(all(cg[d$width==401L]==d$nref_200[d$width==401L]))
print(sequence[[example]])
print(list(plus=forward[[example]],minus=reverse[[example]]))

# 2. Preserve missing values in either pooled track. Require the
# same positions in both groups before calculating the difference.
track <- function(handle,i) {
  array_from_file(handle$values(d$chrom[i],as.integer(d$start[i]),as.integer(d$end[i]),numpy=TRUE))
}
measure <- function(i,tracks) {
  ids <- c(forward[[i]],reverse[[i]])
  strands <- rep(c("+","-"),c(length(forward[[i]]),length(reverse[[i]])))
  inside <- ids>0L & ids<=d$width[i]
  coordinates <- ids[inside]
  if (length(coordinates)!=d$n_CAC[i]) {
    print(d[i,])
    stop("Sequence and stored CAC support differ")
  }
  ctrl <- track(tracks$ctrl,i)[coordinates]
  mut <- track(tracks$mut,i)[coordinates]
  data.table(verification_row=rep.int(d$verification_row[i],length(coordinates)),
    chrom=rep.int(d$chrom[i],length(coordinates)),position0=d$start[i]+coordinates-1L,
    strand=strands[inside],ctrl,mut,paired=is.finite(ctrl) & is.finite(mut),delta_pp=(mut-ctrl)*100)
}
all_regions <- function(indices) {
  handles <- lapply(paths,bigwig$open)
  on.exit(invisible(lapply(handles,function(h) h$close())))
  rbindlist(lapply(indices,measure,tracks=handles))
}
print(head(all_regions(example)))
sites <- all_regions(seq_len(nrow(d)))
write_precise(sites,file.path(gene_out,"cac_positions.tsv.gz"))

# 3. This direct calculation subtracts fractions at each site before
# averaging. The earlier 66l4 calculation subtracted the two site sums
# and divided by the common count.
observed <- sites[,.(cac=.N,common=sum(paired),delta_pp=if (any(paired)) mean(delta_pp[paired]) else NA_real_),
                   by=verification_row]
i <- match(d$verification_row,observed$verification_row)
result <- data.frame(d[c("chrom","start","end","group")],fold=d$Fold,cg_overlap=cg,
           cac=ifelse(is.na(i),0L,observed$cac[i]),common=ifelse(is.na(i),0L,observed$common[i]),
           delta_pp=observed$delta_pp[i])
result$discrepancy <- result$delta_pp-d$CAC_delta
stopifnot(all(result$cac==d$n_CAC),all(result$common==d$CAC_n),
         identical(is.na(result$delta_pp),is.na(d$CAC_delta)))
print(table(result$group,is.finite(result$delta_pp)))
print(summary(result$discrepancy))
write_precise(result,file.path(gene_out,"sites.tsv.gz"))
cat("Saved",nrow(sites),"CAC positions across",nrow(result),"windows in",gene_out,"\n")
