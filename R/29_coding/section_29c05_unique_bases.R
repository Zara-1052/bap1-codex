# 29_coding/section_29c05_unique_bases.R
# How much of each coding gene can be measured without assigning a base twice?
# Unit    One gene or non-overlapping piece of its genomic span.
# Inputs  03a GENCODE genes, 29c04 RefSeq status and masks, 19 long-gene roster.
# Outputs 29_coding/tables/ coding_segments, coding_references, coding_long_segments and overlap audit.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c05_unique_bases.R

library(data.table)
setDTthreads(1L)
source("29_coding/coding_parts.R")
out <- "29_coding/tables"
long <- "19_long_genes/tables"
coding <- m25()
coding[,id:=ensembl]
ref <- fread(file.path(out,"h3k27me1_status.tsv.gz"),na.strings="NA")[auto==TRUE]
ref[,id:=paste0("Ref_",.I-1L)]
masks <- readRDS(file.path(out,"masks.rds"))
black <- rbindlist(masks[c("cre_mask","merged","gap")],use.names=TRUE)
stopifnot(!anyDuplicated(coding$id),nrow(ref)==21342L)

# 29c05.1  Exclude shared portions before the count ----
# Current GENCODE records can overlap, including opposite strands.
# A base with two active labels is excluded for both genes. The
# transcript unions already merge overlapping records.
overlap <- overlap_spans(coding)
g_parts <- subtract_masks(coding,rbind(black,overlap))
r_parts <- subtract_masks(ref,black)
genes <- eligible_genes(coding,g_parts)
genes[,intact:=fraction==1]
references <- eligible_genes(ref,r_parts)
print(genes[,.(genes=.N,retained=sum(retained_bp),input=sum(as.numeric(gene_bp))),by=.(eligible,intact)])
print(genes[name %in% loci,.(name,chrom,gene_bp,retained_bp,fraction,parts,eligible)])
write_precise(overlap,file.path(out,"coding_overlaps.tsv.gz"))
write_precise(references,file.path(out,"coding_references.tsv.gz"))
saveRDS(genes,file.path(out,"gene_eligibility.rds"))

# 29c05.2  Keep both explanations of the reported inclusive width ----
# Counting the raw BED span avoids adding a base at the left.
# Including the previous base instead matches the printed width
# of DiffBind. Treat these as two separate historical analyses.
full <- references[reported==TRUE,.(chrom,start,end,id,width)]
stopifnot(all(full$end-full$start+1L==full$width))
regions <- rbind(g_parts[,.(chrom,start,end,id,scope="coding")],
                 r_parts[,.(chrom,start,end,id,scope="ref_clean")],
                 full[,.(chrom,start,end,id,scope="ref_raw")],
                 full[,.(chrom,start=start-1L,end,id,scope="ref_width")])
stopifnot(!anyDuplicated(regions,by=c("scope","id",coordinates)),all(regions$start>=0L))
print(regions[,.(intervals=.N,ids=uniqueN(id)),by=scope])
write_precise(regions,file.path(out,"coding_segments.tsv.gz"))

# 29c05.3  Reconstruct the separate fixed long-gene comparison ----
# Leave only full 1 kb tiles and exclude every tile touched by a
# Cre or merged artifact mask. The long-gene analysis permits a
# tile shared by two named genes. Check the original 19b widths.
roster <- fread(file.path(long,"genes.tsv.gz"))[,.(chrom,start,end,id=gid)]
intervals <- fread(file.path(long,"intervals.tsv.gz"),select=c("gid","valid_bp"))
stopifnot(!anyDuplicated(roster$id),identical(roster$id,intervals$gid))
roster[,start:=((start+999L)%/%1000L)*1000L]
roster[,end:=(end%/%1000L)*1000L]
bad <- rbindlist(masks[c("cre_mask","merged")])
bad[,start:=(start%/%1000L)*1000L]
bad[,end:=((end+999L)%/%1000L)*1000L]
blocks <- subtract_masks(roster,bad,unique_gene=FALSE)
blocks[,scope:="long"]
lengths <- blocks[,.(total=sum(end-start)),by=id]
computed <- fcoalesce(lengths$total[match(roster$id,lengths$id)],0L)
if (any(computed!=intervals$valid_bp)) {
  print(head(roster[computed!=intervals$valid_bp]))
  stop("Long-gene coverage differs from the independently measured 1 kb totals")
}
cat(sum(computed>0L),"long genes with complete tiles and",sum(touching(blocks,blocks)>1L),
    "pieces touching other pieces\n")
files <- file.path(long,paste0(c("genes","intervals","lab25_weights","lab100_weights"),".tsv.gz"))
write_precise(data.table(path=files,sha256=fingerprint(files)),file.path(out,"coding_long_sources.tsv"))
write_precise(blocks,file.path(out,"coding_long_segments.tsv.gz"))
cat("Saved both masked units and long-gene tiles in",out,"\n")
