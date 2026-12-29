# 29_contacts/section_29p02_restriction_sites.R
# Do the published P7 fragment boundaries and Zic promoter annotations fit mm10?
# Unit    one distinct autosomal fragment and one Zic-region interaction
# Inputs  29p01 full P7 contacts, indexed mm10 FASTA, 03a GENCODE vM25 genes
# Outputs 29_contacts/tables/ restriction tests, local genes and zic_riegman.tsv
# Working directory research/R
# Rscript 29_contacts/section_29p02_restriction_sites.R

library(data.table)
setDTthreads(1L)
out <- "29_contacts/tables"
fa <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
contacts <- readRDS(file.path(out,"p7_contacts.rds"))
genes <- fread("03_regions/tables/all_genes.tsv.gz",na.strings="NA")
autosomes <- paste0("chr",1:19)
local_genes <- c("Zic1","Zic4","Gm29478","Gm28703")
# Two observed mutant H3K27me3 acquisitions and the center of a
# separate ABC prediction motivated the locus inspection.
landmarks <- c(peakA=91405758L,peakB=91409943L,abc=90693310L)

# 29p02.1  Test the converted intervals against the HindIII sequence ----
# A promoter can have several partners. Count each fragment just once.
# HindIII cuts after A in AAGCTT. A zero-based boundary b should have
# its motif beginning at b-1, equivalent to one-based position b.
fragments <- unique(rbind(contacts[,.(chrom=bait_chrom,start=bait_start,end=bait_end)],
                          contacts[,.(chrom=pif_chrom,start=pif_start,end=pif_end)]))
setorder(fragments,chrom,start,end)
stopifnot(!anyDuplicated(fragments[,.(chrom,start)]))
tested <- fragments[chrom %in% autosomes]
index <- fread(paste0(fa,".fai"),header=FALSE,select=1:2,col.names=c("chrom","length"))
both_ends <- melt(tested,id.vars="chrom",variable.name="side",value.name="boundary",variable.factor=FALSE)
both_ends[,size:=index$length[match(chrom,index$chrom)]]
stopifnot(all(both_ends$boundary<=both_ends$size))
internal <- both_ends[boundary>0L & boundary<size]
stopifnot(min(internal$boundary)>=2L,all(internal$boundary+6L<=internal$size))
# An eight-base query gives all three possible six-base motifs.
queries <- unique(internal[,.(chrom,boundary)])[order(chrom,boundary)]
ranges <- GenomicRanges::GRanges(queries$chrom,IRanges::IRanges(queries$boundary-1L,width=8L))
queries[,sequence:=as.character(Rsamtools::scanFa(fa,param=ranges))]
internal[queries,sequence:=i.sequence,on=.(chrom,boundary)]
stopifnot(!anyNA(internal$sequence))
boundary_tests <- rbindlist(lapply(-1:1,function(shift_bp) {
  internal[,.(shift=shift_bp,matches=sum(substr(sequence,2L+shift_bp,7L+shift_bp)=="AAGCTT"),
             tested=.N),by=.(chrom,side)]
}))[order(chrom,-xtfrm(side),shift)]
failed <- internal[substr(sequence,2L,7L)!="AAGCTT"]
if (nrow(failed)) {
  print(head(failed))
  stop("Inspect the release and coordinate convention")
}
print(boundary_tests[,.(matches=sum(matches),tested=sum(tested)),by=.(side,shift)])
fwrite(boundary_tests,file.path(out,"riegman_boundaries.tsv"),sep="\t")
fwrite(internal,file.path(out,"boundary_sequences.tsv.gz"),sep="\t")

# 29p02.2  Locate the annotated TSS in either member of each pair ----
# Gene-level starts and the individual transcript names attached
# to a bait can imply different interpretations of the same fragment.
region <- genes[chrom=="chr9" & start<92000000L & end>90500000L]
fwrite(region,file.path(out,"zic_region_genes.tsv"),sep="\t",na="NA")
selected <- region[name %in% local_genes]
print(selected[,.(name,gene_id,strand,tss)])
stopifnot(setequal(selected$name,local_genes),!anyDuplicated(selected$name))
positions <- c(setNames(selected$tss,selected$name)[local_genes],landmarks)
local <- contacts[bait_chrom=="chr9"]
for (locus in names(positions)) {
  site <- positions[[locus]]
  local[,(paste0("bait_",locus)):=bait_start<=site & site<bait_end]
  local[,(paste0("pif_",locus)):=pif_start<=site & site<pif_end]
}
flags <- setdiff(names(local),names(contacts))
zic <- local[rowSums(local[,..flags])>0][order(interaction_absolute_distance)]
print(zic[,.(n=.N,marked=sum(active),first_pif=min(pif_start)),by=bait_position])
print(zic[pif_abc | pif_peakA | pif_peakB | pif_Gm28703,
          .(bait_position,PIF_position,active,bait_ensembl_transcript_name)])
fwrite(zic,file.path(out,"zic_riegman.tsv"),sep="\t",na="NA")
cat(sprintf("Saved tests of %d autosomal fragments and %d Zic-area interactions in %s\n",
            nrow(tested),nrow(zic),out))
