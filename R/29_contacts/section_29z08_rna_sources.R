# 29_contacts/section_29z08_rna_sources.R
# Can the adult RNA alignments identify the same genes and transcriptional strands at Zic?
# Unit    a transcript exon or splice junction, and one independently matched RNA library
# Inputs  GENCODE vM10, 10a libraries and gene annotation, 10e size factors,
#         12a alignment depths and 29p02 vM25 coordinates
# Outputs 29_contacts/tables/ zic_rna_exons.tsv, annotated junctions and zic_rna_libraries.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z08_rna_sources.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
mouse <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"rnaseq/mouse")
gtf <- file.path(mouse,"gencode.vM10.annotation.gtf")
names_zic <- c("Zic1","Zic4","Gm29478","Gm28703","Gm28652","Gm31409")
names_all <- c(names_zic,"Eomes")
v10 <- fread("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
v25 <- fread(file.path(out,"zic_region_genes.tsv"))

# 29z08.1  Reconcile the renamed lincRNA with a versioned identifier ----
# The first symbol-only query missed Gm31409. Test that its earlier
# symbol resolves to exactly the same stable record and interval.
unmatched <- setdiff(names_all,v10$gene_symbol)
print(unmatched)
alias <- v10[gene_id %in% v25[name %in% unmatched,gene_id]]
print(alias)
stopifnot(nrow(alias)==1L,alias$gene_symbol=="RP24-90N20.1",identical(unmatched,"Gm31409"))
v10[,recorded_symbol:=gene_symbol]
v10[gene_id==alias$gene_id,gene_symbol:="Gm31409"]
chosen <- v10[gene_symbol %in% names_all]
stopifnot(!anyDuplicated(chosen$gene_symbol),setequal(chosen$gene_symbol,names_all))
local <- chosen[gene_symbol!="Eomes"]
aligned <- v25[match(local$gene_symbol,name)]
stopifnot(all(aligned$gene_id==local$gene_id),all(aligned$chrom==local$chrom),
          all(aligned$start==local$start),all(aligned$end==local$end),all(aligned$strand==local$strand))
fwrite(chosen,file.path(out,"zic_rna_genes.tsv"),sep="\t")

# 29z08.2  Convert closed GTF exons to BED and order within transcripts ----
# Adjacent exons define one annotated intron only when they occur on
# the same transcript. The union of all exons is useful for a separate
# question about exonic support in any isoform.
read_local_exons <- function(gtf,symbols) {
  connection <- file(gtf,"rt")
  on.exit(close(connection))
  rows <- list()
  repeat {
    block <- readLines(connection,n=100000L,warn=FALSE)
    if (!length(block)) break
    candidates <- block[grepl("\texon\t",block,fixed=TRUE)]
    selected <- grep('gene_name "(Zic1|Zic4|Gm29478|Gm28703|Gm28652|RP24-90N20[.]1|Gm31409|Eomes)"',
                     candidates,value=TRUE)
    if (!length(selected)) next
    fields <- tstrsplit(selected,"\t",fixed=TRUE)
    attr <- function(tag) sub(paste0('.*[ ;]',tag,' "([^"]+)".*'),"\\1",fields[[9]])
    gene <- attr("gene_name")
    name <- symbols$gene_symbol[match(gene,symbols$recorded_symbol)]
    stopifnot(!anyNA(name))
    rows[[length(rows)+1L]] <- data.table(gene=name,transcript=attr("transcript_id"),
        chrom=fields[[1]],start=as.integer(fields[[4]])-1L,end=as.integer(fields[[5]]),strand=fields[[7]])
  }
  rbindlist(rows)
}
exons <- read_local_exons(gtf,chosen)
ordered <- unique(exons)[order(gene,transcript,start,end)]
ordered[,next_exon:=shift(start,type="lead"),by=.(gene,transcript)]
junctions <- unique(ordered[!is.na(next_exon),.(gene,intron_start=end,intron_end=next_exon)])
stopifnot(all(junctions$intron_start<junctions$intron_end))
span <- exons[,.(left=min(start),right=max(end),n=uniqueN(paste(start,end))),by=gene]
index <- match(chosen$gene_symbol,span$gene)
stopifnot(all(span$left[index]==chosen$start),all(span$right[index]==chosen$end))
print(span)
print(junctions[gene=="Zic1"])
fwrite(exons,file.path(out,"zic_rna_exons.tsv"),sep="\t")
fwrite(junctions,file.path(out,"zic_annotated_introns.tsv"),sep="\t")

# 29z08.3  Match accession, genotype, library size and the five strata ----
# RNA size factors and geometric-mean-scaled STAR depths define two
# different denominators. Preserve both before fitting a gene model.
biology <- fread("10_rna/tables/public_rnaseq_biology.tsv",
                 colClasses=c(birth_date="character",collection_date="character"))[stage=="adult"]
quality <- fread("12_splicing/tables/adult_original_alignment_qc.tsv")
factors <- fread("10_rna/tables/adult_te_size_factors.tsv")
setnames(biology,"public_name","sample")
setnames(quality,"public_name","sample")
factors[,condition:=tolower(condition)]
stopifnot(!anyDuplicated(biology$sample),!anyDuplicated(quality$sample),!anyDuplicated(factors$sample))
qi <- match(biology$sample,quality$sample)
si <- match(biology$sample,factors$sample)
stopifnot(!anyNA(qi),!anyNA(si),nrow(biology)==14L,all(quality$accession[qi]==biology$accession),
          all(quality$condition[qi]==biology$condition),all(factors$condition[si]==biology$condition))
libraries <- copy(biology)
libraries[,STAR_unique_pairs:=quality$STAR_unique_pairs[qi]]
libraries[,size_factor:=factors$size_factor[si]]
libraries[,depth_sf:=STAR_unique_pairs/exp(mean(log(STAR_unique_pairs)))]
libraries[,stratum:=paste(age_days,sex,birth_date,collection_date,sep="_")]
matched <- with(libraries,table(stratum,condition))
print(matched)
stopifnot(nrow(matched)==5,all(matched[,"ctrl"]==matched[,"mut"]))
write_precise(libraries,file.path(out,"zic_rna_libraries.tsv"))
paths <- file.path(mouse,"aligned",paste0(libraries$sample,"_Aligned.sortedByCoord.out.bam"))
bam <- data.table(sample=libraries$sample,path=paths,bytes=file.size(paths),
                  index_sha256=vapply(paste0(paths,".bai"),digest::digest,"",algo="sha256",file=TRUE))
stopifnot(!anyNA(bam$bytes))
fwrite(bam,file.path(out,"zic_bam_sources.tsv"),sep="\t")
annotation <- data.table(path=gtf,sha256=digest::digest(gtf,algo="sha256",file=TRUE))
fwrite(annotation,file.path(out,"zic_gtf.tsv"),sep="\t")
cat("Saved RNA annotation, library denominators and alignment file roster in",out,"\n")
