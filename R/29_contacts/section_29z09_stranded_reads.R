# 29_contacts/section_29z09_stranded_reads.R
# Does the RNA at each Zic-region gene align to its exons and known junctions?
# Unit    a named fragment on a single RNA strand in one adult BAM
# Inputs  29z08 exons, splice junctions and alignment roster, 10a genes and 12d Eomes counts
# Outputs 29_contacts/tables/ zic_rna_counts.tsv, splice and tile measurements, fragment flags
# Working directory research/R in cleave
# Rscript 29_contacts/section_29z09_stranded_reads.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_rna_fragments.R")
out <- "29_contacts/tables"
sources <- fread(file.path(out,"zic_bam_sources.tsv"))
targets <- fread(file.path(out,"zic_rna_genes.tsv"))
exons <- fread(file.path(out,"zic_rna_exons.tsv"))
junctions <- fread(file.path(out,"zic_annotated_introns.tsv"))
genes <- fread("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
comparison <- fread("12_splicing/tables/adult_targeted_gene_body_counts.tsv")[gene_symbol=="Eomes"]
reference <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa.fai")
chr9_length <- fread(reference,header=FALSE)[V1=="chr9",V2]
limits <- c(90200000L,92100000L)
tile_bp <- 1000L

# 29z09.1  Trace one Zic1 fragment through orientation and splice assignment ----
# Zic4 is on the opposite strand. A read on the Zic1 strand can
# overlap Zic4 genomically even if its RNA source is unambiguous.
bam <- sources$path[1]
target <- targets[gene_symbol=="Zic1"]
reads <- rna_fragments(bam,target$chrom,target$start,target$end)
example <- classify_gene(reads,target,genes,exons,junctions)
print(example$counts)
fragment <- example$fragments[annotated_splice==TRUE & clear_body==FALSE][1]
print(fragment)
print(reads$blocks[reads$id==fragment$id])
print(reads$junctions[id==fragment$id])

# 29z09.2  Recount every alignable gene and every 1 kb tile ----
# An intronic-only fragment is a retained sense fragment with no exon
# hit. Splicing and the alternative promoter bins are additional flags.
# Use all overlapping genes for the neighbor exclusion.
rows <- bins <- splices <- audit <- list()
for (i in seq_len(nrow(sources))) {
  sample_id <- sources$sample[i]
  bam <- sources$path[i]
  lengths <- Rsamtools::scanBamHeader(bam)[[1]]$targets
  stopifnot(lengths[["chr9"]]==chr9_length)
  locus <- rna_fragments(bam,"chr9",limits[1],limits[2])
  track <- tile_counts(locus,seq.int(limits[1],limits[2]-tile_bp,by=tile_bp),tile_bp)
  bins[[sample_id]] <- cbind(track,sample=sample_id)
  for (j in seq_len(nrow(targets))) {
    target <- targets[j]
    gene_name <- target$gene_symbol
    this <- rna_fragments(bam,target$chrom,target$start,target$end)
    classified <- classify_gene(this,target,genes,exons,junctions)
    key <- paste(sample_id,gene_name)
    rows[[key]] <- cbind(sample=sample_id,gene=gene_name,classified$counts)
    if (nrow(classified$splice)) splices[[key]] <- cbind(sample=sample_id,gene=gene_name,classified$splice)
    audit[[key]] <- cbind(sample=sample_id,gene=gene_name,classified$fragments)
  }
  cat(sample_id,nrow(locus$fragments),"fragment-strand keys retrieved in the Zic region\n")
}
counts <- rbindlist(rows)
print(counts[,.(body=mean(body),exon=mean(exon),intron=mean(intron),
                clear_exon=mean(clear_exon),opposite=mean(opposite)),by=gene])

# 29z09.3  Recover an earlier count from a different chromosome 9 gene ----
# Eomes was counted under the RNA chapter's independent implementation.
# Agreement at Eomes checks the counting rules on the same libraries.
control <- counts[gene=="Eomes"][match(comparison$sample,sample)]
stopifnot(nrow(control)==14L,all(control$body==comparison$n_fragments_gene_body),
          all(control$exon==comparison$n_exon_any_fragments),
          all(control$intron==comparison$n_intronic_only_fragments),
          all(control$spliced==comparison$n_spliced_fragments))
fwrite(counts,file.path(out,"zic_rna_counts.tsv"),sep="\t")
fwrite(rbindlist(splices),file.path(out,"zic_rna_splice.tsv"),sep="\t")
fwrite(rbindlist(bins),file.path(out,"zic_rna_tiles.tsv.gz"),sep="\t")
saveRDS(rbindlist(audit),file.path(out,"zic_fragment_flags.rds"))
cat("Saved fragment, junction and tile measurements in",out,"\n")
