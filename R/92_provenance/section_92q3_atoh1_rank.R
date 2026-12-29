# 92_provenance/section_92q3_atoh1_rank.R
# Is the footprint more enriched than other strongly SUZ12-marked regions?
# Unit  a complete autosomal 500 bp bin in a laboratory BigWig
# Inputs  92q2 genome sums per chromosome for SUZ12 and 13 tested tracks
# Outputs  92_provenance/tables/markers/{suz12_candidates,atoh1_rank,atoh1_reference,
#          suz12_signal}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92q3_atoh1_rank.R

source("92_provenance/marker_tracks.R")
out <- "92_provenance/tables/markers"
folder <- file.path(out,"genome")
load_bins <- function(id) readRDS(file.path(folder,paste0(id,".rds")))
width <- 500L
limit <- 500L
reference <- load_bins("earlier_SUZ12")
ids <- c(paste0("earlier_IgG_aligned_reads_",c("ctrl","mut")),
       paste0("earlier_H3K9me3ctrl",1:2),"earlier_H3K27me1ctrl1",paste0("plotted_ATACctrl",1:2),
       paste0("plotted_ATACmut",2:3),paste0("plotted_H3K27me3ctrl",1:2),paste0("plotted_H3K27me3mut",1:2))

# 92q3.1  Select the strongest reference positions independently of IgG ----
# The original reference omitted incomplete terminal bins and selected
# from its strongest 600. Exclude all three 500 bp footprint bins before
# taking 500 candidates. Check whether ties could affect this boundary.
offset <- c(0,head(cumsum(lengths(reference)),-1L))
x <- unlist(reference,use.names=FALSE)
footprint <- sites[region=="footprint"]
index <- offset[match(footprint$chrom,names(reference))]+
         seq.int(footprint$start,footprint$end-1L,by=width)%/%width+1L
highest <- head(order(-x,method="radix"),600L)
rank_table <- data.table(position=highest,rank=seq_along(highest),signal=x[highest])
rank_table[,chromosome:=findInterval(position-1L,offset)]
rank_table[,`:=`(chrom=names(reference)[chromosome],start=(position-1L-offset[chromosome])*width,
         atoh1=position %in% index)]
rank_table[,selected:=!atoh1 & cumsum(!atoh1)<=limit]
chosen <- rank_table[selected==TRUE,position]
stopifnot(length(chosen)==limit)
threshold <- min(x[chosen])
ties <- sum(x==threshold)
if (ties>1L) stop("Inspect the tied SUZ12 cutoff before relying on the selected list")
focus <- data.table(chrom=footprint$chrom,start=seq.int(footprint$start,footprint$end-1L,by=width),
          position=index,rank=vapply(index,function(i) sum(x>x[i])+1L,integer(1)),
          tied=vapply(index,function(i) sum(x==x[i]),integer(1)))
print(focus)
write_precise(focus,file.path(out,"atoh1_reference.tsv"))
write_precise(rank_table,file.path(out,"suz12_candidates.tsv"))

# 92q3.2  Rank the mean of the three focal bins against every single bin --
# A strictly larger value outranks the target. This comparison uses
# single bins in the genome, not 1.5 kb sliding windows.
measure <- function(id) {
    data <- load_bins(id)
    stopifnot(identical(lengths(data),lengths(reference)))
    values <- unlist(data,use.names=FALSE)
    background <- mean(values)
    atoh1 <- mean(values[index])
    selected <- values[chosen]/background
    enrichment <- atoh1/background
    score <- data.table(id=id,atoh1_enrich=enrichment,atoh1_rank_genomewide=sum(values>atoh1)+1L,
          n_bins=length(values),SUZ12top500_median_enrich=median(selected),
          SUZ12top500_p95=quantile(selected,.95,type=7,names=FALSE),SUZ12top500_max=max(selected),
          atoh1_vs_top500_median=enrichment/median(selected))
    list(score=score,signal=data.table(id=id,position=chosen,enrichment=selected))
}
results <- lapply(ids,measure)
scores <- rbindlist(lapply(results,"[[","score"))
print(scores[,.(id,atoh1_enrich,atoh1_rank_genomewide,SUZ12top500_median_enrich)])
write_precise(scores,file.path(out,"atoh1_rank.tsv"))
write_precise(rbindlist(lapply(results,"[[","signal")),file.path(out,"suz12_signal.tsv"))
cat("Saved reference bins and all",length(ids),"scores under",out,"\n")
