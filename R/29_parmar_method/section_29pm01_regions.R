# 29_parmar_method/section_29pm01_regions.R
# Which measurements could reconstruct the adult H2AK119ub comparison?
# Unit    one mm10 BED record and one adult control or mutant library
# Inputs  late H3K27me3 peaks, UCSC transcript BED, 24e1 and 20a rosters
# Outputs region and sample rosters, 50 pilot peaks and 120 validation rows
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm01_regions.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("shared/formats.R")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
late <- "/data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed"
coding <- "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed"
track_info <- "24_scale/tables/trace/version_hashes.tsv"
public_info <- "20_fragments/tables/public_metadata.tsv"
seed <- 20261219L
autosomes <- paste0("chr",1:19)
keys <- c("chrom","start","end")

# 29pm01.1  What do the two region lists represent? ----
# One annotated BED record enters the analysis once, including two
# transcript names sharing the same coordinates. Length scaling uses
# the entire gene span, including introns. No exon blocks are removed.
peaks <- fread(late,header=FALSE)
genes <- fread(coding,header=FALSE)
late_rows <- peaks[,.(set="me3late",row=.I,chrom=V1,start=V2,end=V3,identifier=V6)]
gene_rows <- genes[,.(set="pcgenes",row=.I,chrom=V1,start=V2,end=V3,identifier=V4)]
regions <- rbind(late_rows,gene_rows)
regions[,width:=end-start]
regions[,location:=fifelse(chrom %in% autosomes,"autosome",
    fifelse(chrom %in% c("chrX","chrY","chrM"),chrom,"other contig"))]
regions[,duplicate:=duplicated(.SD),by=set,.SDcols=keys]
# The audit ran the BED in four consecutive pieces. Retain the
# boundary assignment even when now reading one chromosome at a time.
regions[,chunk:=(row-1L)%/%ceiling(.N/4),by=set]
print(regions[,.(rows=.N,duplicate_rows=sum(duplicate),shortest=min(width),longest=max(width)),by=.(set,location)])
print(head(regions[duplicate==TRUE]))
stopifnot(min(regions$width)>0,min(regions$start)>=0)
write_precise(regions,file.path(out,"regions.tsv.gz"))

# 29pm01.2  Keep each library in the physical matrix order ----
# The first six are controls and the next six mutants. The order
# matters for checking the seam between one sample and the next.
tracks <- fread(track_info,colClasses=list(character="date"))
public <- fread(public_info,colClasses=list(character="collection_date"))
libraries <- tracks[,.(lib,genotype,date,srr,plotted,input,plotted_hash,input_hash)]
mapped <- public[match(libraries$srr,run_accession)]
stopifnot(identical(libraries$lib,c(paste0("Ctrl",1:6),paste0("Mut",1:6))),
    identical(mapped$public_name,paste0("H2AK119ubLate",libraries$lib)),
    identical(mapped$collection_date,libraries$date))
libraries[,label:=paste0("H2AK119ub",lib)]
libraries[,c("sex","age"):=list(mapped$sex,mapped$age)]
print(libraries[,.(lib,genotype,date,srr,age,sex)])
print(libraries[,.(libraries=.N),by=.(genotype,sex)])
write_precise(libraries,file.path(out,"libraries.tsv"))
write_precise(data.table(file=c(late,coding),md5=unname(tools::md5sum(c(late,coding)))),
              file.path(out,"bed_versions.tsv"))

# 29pm01.3  Can a short panel expose failures on very long or short genes? ----
# Keep the generator and the two successive uniform draws without
# replacement. The peak sample is sorted after drawing. Only the gene
# sample is restricted to autosomes and X. Stable ties retain BED order.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
pool <- regions[set=="pcgenes" & chrom %in% c(autosomes,"chrX")]
peak_index <- sort(array_from_file(rng$choice(nrow(peaks),60L,replace=FALSE))+1L)
gene_index <- array_from_file(rng$choice(nrow(pool),40L,replace=FALSE))+1L
sampled <- rbindlist(list(peak=regions[set=="me3late"][peak_index],
  gene=pool[gene_index],longest=pool[order(-width,row)][1:10],shortest=pool[order(width,row)][1:10]),
  idcol="draw")
sampled[,keep:=!duplicated(.SD),by=set,.SDcols=keys]
print(sampled[,.(n=.N,kept=sum(keep),minimum=min(width),maximum=max(width)),by=draw])
write_precise(sampled,file.path(out,"drawn_rows.tsv"))
fwrite(sampled[keep==TRUE,..keys],file.path(out,"validation.bed"),sep="\t",col.names=FALSE)
# The initial timing trial used the first 50 complete six-column records.
fwrite(peaks[1:50],file.path(out,"pilot.bed"),sep="\t",col.names=FALSE)
cat("Saved BED and library records in",out,"\n")
