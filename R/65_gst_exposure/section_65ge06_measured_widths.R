# 65_gst_exposure/section_65ge06_measured_widths.R
# Does treating every GST test as a fixed 401 bp summit omit valid local assignments?
# Unit    A clean DNA interval and each intersecting tested GST peak on its chromosome.
# Inputs  65ge04 eligible genes, 66q1 assigned GST tests and two exclusion masks.
# Outputs 65_gst_exposure/tables/{range_links.tsv.gz,local_widths.tsv,
#         local_by_ranges.tsv.gz,range_strata.tsv,common_odds.tsv}.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_exposure/section_65ge06_measured_widths.R

suppressPackageStartupMessages(library(GenomicRanges))
source("65_gst_exposure/local_inputs.R")
d <- read_local("eligibility_analyzed.tsv.gz")
masks <- chromosome_masks()
all <- gst_input()
peak <- subset(all,SYMBOL %in% d$gene & seqnames %in% autosomes)
stopifnot(!anyNA(peak$SYMBOL),all(peak$width>=401L),all(peak$end-peak$start+1L==peak$width))
print(table(wider=peak$width>401L,significant=peak$FDR<threshold))

# 1. The initial verification stopped because some GST peaks span
# more than 401 bp. Keep the entire measured interval. Test exclusions
# before asking whether the annotated and intersected symbols agree.
genomic <- as_bed_ranges(d)
ranges <- GRanges(peak$seqnames,IRanges(peak$start,peak$end))
bad <- as_bed_ranges(do.call(rbind,masks))
valid <- !overlapsAny(ranges,bad)
stopifnot(!any(overlapsAny(genomic,bad)))
hits <- findOverlaps(genomic,ranges,ignore.strand=TRUE)
i <- queryHits(hits)
j <- subjectHits(hits)
gain <- with(peak,FDR<threshold & Fold>0)
links <- data.frame(gene=d$gene[i],assigned=peak$SYMBOL[j],gene_row=i,
         peak_row=peak$input_row[j],overlap_bp=pmin(d$end[i],peak$end[j])-pmax(d$start[i],peak$start[j]-1L),
         clean=valid[j],same=d$gene[i]==peak$SYMBOL[j],width=peak$width[j],gain=gain[j])
stopifnot(all(links$overlap_bp>0))
keep <- links$clean & links$same
print(head(links[keep & links$width>401L,]))
write_precise(links,file.path(local_tables,"range_links.tsv.gz"))

# 2. Reconstruct the ranking independently within each eligible
# symbol, then compare membership with or without the wider records.
order_by_distance <- order(peak$SYMBOL,abs(peak$distanceToTSS),peak$start,peak$end)
nearest <- order_by_distance[match(d$gene,peak$SYMBOL[order_by_distance])]
stopifnot(all(peak$start[nearest]==d$GST_peak_start),all(gain[nearest]==d$GST_by_position))
count <- function(selection) tabulate(i[selection],nrow(d))
local <- data.frame(gene=d$gene,chrom=d$chrom,start=d$start,end=d$end,
     nearest=peak$input_row[nearest],n=count(keep),gain=count(keep & links$gain),
     n401=count(keep & links$width==401L),gain401=count(keep & links$gain & links$width==401L),
     edge_opposed=d$edge_opposed)
stopifnot(all(local$n==d$n_local_clean),all(d$any_local_clean==(local$n>0)),
          all(d$GST_local_clean_gain==(local$gain>0)))
print(head(subset(local,(n>0)!=(n401>0) | (gain>0)!=(gain401>0))))
write_precise(local,file.path(local_tables,"local_by_ranges.tsv.gz"))
width_summary <- function(n,gains,label) {
  x <- n>0
  data.frame(label,assignments=sum(n),gain_assignments=sum(gains),genes=sum(x),
       gene_gains=sum(gains>0),joint_gain=sum(d$edge_opposed & gains>0),
       others=sum(x & gains==0),joint_other=sum(x & gains==0 & d$edge_opposed))
}
widths <- rbind(width_summary(local$n,local$gain,"all observed"),
                width_summary(local$n401,local$gain401,"only exact 401 bp"))
print(widths)
write_precise(widths,file.path(local_tables,"local_widths.tsv"))

# 3. Match the number of opportunities for a GST gain, interval width
# and covered CpGs in powers-of-two bins. Keep only bins containing
# both gain and comparison genes. The case and control groups in each
# bin get equal aggregate mass, the inverse sum of inverse group sizes.
k <- local$n>0
x <- local$gain[k]>0
y <- d$edge_opposed[k]
strata <- with(d,interaction(floor(log2(n_local_clean[k])),floor(log2(width_bp[k])),
                             floor(log2(num_contexts[k])),drop=TRUE))
cells <- table(gain=x,opposed=y,group=strata)
n <- apply(cells,c(1,3),sum)
usable <- colSums(n>0)==2L
common <- cells[,,usable]
weights <- 1/colSums(1/n[,usable])
rates <- as.numeric((common[,2,]/n[,usable]) %*% (weights/sum(weights)))*100
test <- mantelhaen.test(common,correct=FALSE)
print(test)
stratum <- data.frame(group=dimnames(cells)[[3]],gain_n=n[2,],other_n=n[1,],
                      gain_joint=cells[2,2,],other_joint=cells[1,2,],included=usable,
                      mass=ifelse(usable,1/colSums(1/n),0))
result <- data.frame(eligible=sum(k),common=sum(common),shared_groups=sum(usable),
    gain_pct=rates[2],other_pct=rates[1],odds=unname(test$estimate),lo=test$conf.int[1],
    hi=test$conf.int[2],chi_square=unname(test$statistic),p=test$p.value)
print(result)
write_precise(stratum,file.path(local_tables,"range_strata.tsv"))
write_precise(result,file.path(local_tables,"common_odds.tsv"))
cat("Saved every local assignment and the common odds check in",local_tables,"\n")
