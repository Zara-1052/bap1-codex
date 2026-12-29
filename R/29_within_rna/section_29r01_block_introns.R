# 29_within_rna/section_29r01_block_introns.R
# Which strict intronic bases also lie inside a measured chromatin block?
# Unit    A disjoint piece of a vM10 gene tenth and its vM25 25 kb block.
# Inputs  17a strict introns and 29c08 usable chromatin spans in mm10.
# Outputs 29_within_rna/tables/within.saf, interval crosswalks, block
#         lengths, rejected intersections and support at four thresholds.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r01_block_introns.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_within_rna/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
introns <- "17_introns/tables"
coding <- "29_coding/tables"
raw <- fread(file.path(introns,"intron.saf"))
lengths <- fread(file.path(introns,"intron_regions.tsv.gz"))
positions <- fread(file.path(coding,"me1_blocks_positions.tsv.gz"))
parts <- fread(file.path(coding,"me1_blocks_parts.tsv.gz"))
cutoffs <- c(1L,5000L,10000L,15000L)

# 29r01.1  Link the two annotations by interval, stable ID and strand ----
# SAF starts at one. Convert to [start,end) for clipping. The last
# underscore in the label separates the oriented tenth from its gene.
old <- raw[,.(decile_id=GeneID,chrom=Chr,start=Start-1L,end=End,strand=Strand)]
old[,id:=sub("_[0-9]+$","",decile_id)]
stopifnot(all(old$chrom %in% autos),all(old$start<old$end),all(touching(old,old)==1L))
before <- old[,.(bp=sum(end-start)),by=decile_id]
stopifnot(setequal(before$decile_id,lengths$GeneID),
          all(before$bp==lengths$length[match(before$decile_id,lengths$GeneID)]))
blocks <- parts[id %in% positions[expressed==TRUE,id]]
j <- match(blocks$block,positions$block)
stopifnot(!anyNA(j),identical(positions$id[j],blocks$id),all(touching(blocks,blocks)==1L))
blocks[,strand:=positions$strand[j]]
hits <- matches(old,blocks)
i <- hits$i
j <- hits$j
intersections <- data.table(input=i-1L,block=blocks$block[j],chrom=old$chrom[i],
  start=pmax(old$start[i],blocks$start[j]),end=pmin(old$end[i],blocks$end[j]),
  decile_id=old$decile_id[i],id10=old$id[i],id25=blocks$id[j],strand10=old$strand[i],
  strand25=blocks$strand[j])
stopifnot(all(intersections$start<intersections$end))
intersections[,agree:=id10==id25 & strand10==strand25]
rejected <- intersections[agree==FALSE]
print(rejected)
clipped <- intersections[agree==TRUE][order(input,start)]
write_precise(rejected,file.path(out,"unmatched_introns.tsv"))
cat(nrow(clipped),"of",nrow(intersections),"intersections agree on parent and orientation\n")

# 29r01.2  Keep every existing boundary, adding cuts only inside its own row ----
# Pieces outside a measured block still belong to their original tenth.
# Block -1 keeps those bases available for the count conservation check.
endpoints <- unique(rbindlist(list(data.table(input=seq_len(nrow(old))-1L,pos=old$start),
  data.table(input=seq_len(nrow(old))-1L,pos=old$end),clipped[,.(input,pos=start)],
  clipped[,.(input,pos=end)])))[order(input,pos)]
endpoints[,right:=shift(pos,type="lead")]
endpoints[,last:=!duplicated(input,fromLast=TRUE)]
segments <- endpoints[last==FALSE,.(input,start=pos,end=right)]
segments[,block:= -1L]
index <- segments[clipped,on=c("input","start","end"),which=TRUE]
stopifnot(!anyNA(index),!anyDuplicated(index))
segments[index,block:=clipped$block]
segments[,c("id","decile_id","chrom","strand"):=old[input+1L,.(id,decile_id,chrom,strand)]]
segments[,bp:=end-start]
segments[,label:=paste(decile_id,block,sep="__")]
conserved <- segments[,.(bp=sum(bp)),by=input]
stopifnot(identical(conserved$input,seq_len(nrow(old))-1L),all(conserved$bp==old$end-old$start),
          all(segments$bp>0),all(touching(segments,segments)==1L))
print(segments[decile_id==old$decile_id[1L]][1:3])
saf <- segments[,.(GeneID=label,Chr=chrom,Start=start+1L,End=end,Strand=strand)]
fwrite(saf,file.path(out,"within.saf"),quote=FALSE,sep="\t")
write_precise(segments,file.path(out,"within_rna_parts.tsv.gz"))

# 29r01.3  Collect parts with the same tenth and block ----
# Two disjoint pieces can share a count label. Treat the tenth as
# unchanged only when every piece maps to one label after clipping.
units <- segments[,.(bp=sum(bp)),by=.(label,id,decile_id,block)][order(label)]
units[,unchanged:=.N==1L,by=decile_id]
stopifnot(!anyDuplicated(units$label))
length_by_block <- units[block>=0L,.(intron_bp=sum(bp)),by=block]
sum_clips <- clipped[,.(bp=sum(end-start)),by=block]
u <- positions[,.(id,name,chrom,block,strand,start,end,bp,expressed,internal)]
u[,intron_bp:=fcoalesce(length_by_block$intron_bp[match(block,length_by_block$block)],0L)]
stopifnot(all(u$intron_bp<=u$bp),all(u$intron_bp==fcoalesce(sum_clips$bp[match(u$block,sum_clips$block)],0L)))
u[,fraction:=intron_bp/bp]
cat(sum(units$unchanged),"unchanged tenths of",uniqueN(units$decile_id),"\n")
support <- rbindlist(lapply(cutoffs,function(cutoff) {
  interval <- u[expressed & internal & intron_bp>=cutoff]
  data.table(minimum_bp=cutoff,blocks=nrow(interval),genes=uniqueN(interval$id),
             two_blocks=sum(table(interval$id)>=2L))
}))
print(support)
write_precise(units,file.path(out,"within_rna_units.tsv.gz"))
write_precise(u,file.path(out,"within_rna_blocks.tsv.gz"))
write_precise(support,file.path(out,"available_sequence.tsv"))
cat("Saved",nrow(saf),"SAF rows and",nrow(units),"count labels in",out,"\n")
