# 29_me1_prediction/section_29mp01_gene_measurements.R
# Can we measure sequence, RNA and H3K36me2 on exactly the bases used for the coding counts?
# Unit    one retained piece of a coding gene, later pooled by measured width
# Inputs  29c05 and 29c14 coding genes, mm10 FASTA, 27f masks, 02b tracks, 03b gene means and 10 RNA
# Outputs 29_me1_prediction/tables/ me1_predictor_basis and source records, piece areas and unpaired RNA list
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp01_gene_measurements.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("27_esc/window_features.R")
source("29_coding/block_measurements.R")
out <- "29_me1_prediction/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
inputs <- c("29_coding/tables/coding_methyl_forms.tsv.gz","29_coding/tables/coding_segments.tsv.gz",
       "29_k36/tables/k36_metadata.tsv","10_rna/tables/public_rnaseq_biology.tsv",
       "10_rna/tables/salmon_joint_unadjusted_normalized_counts.tsv")
genes <- fread(inputs[1L],dec=".")
pieces <- fread(inputs[2L])[scope=="coding" & id %in% genes$id]
samples <- fread(inputs[3L])[mark=="H3K36me2"][order(condition,rep)]
tracks <- samples$track
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29mp01.1  Verify the disjoint coding measurements before using gene lengths ----
stopifnot(nrow(genes)==17936L,all(genes$eligible),!anyDuplicated(genes$id),length(tracks)==12L,
      all(touching(pieces,pieces)==1L),all(samples$rep==rep(1:6,2L)))
index <- match(pieces$id,genes$id)
pieces[,width:=end-start]
stopifnot(!anyNA(index),all(genes$chrom[index]==pieces$chrom),
          all(genes$start[index]<=pieces$start & genes$end[index]>=pieces$end),
          all(rowsum(pieces$width,index)==genes$retained_bp))
print(head(pieces[id==genes$id[which(genes$retained_bp<genes$gene_bp)[1L]]]))

# 29mp01.2  Recount the bases and integrate each signal independently ----
# Include a CpG when its C is inside. Its G can be outside.
# Do not extend the GC denominator or plot signal. As in
# 29c08 the terminal signal bins contribute only their overlap.
measure_coding <- function(chr) {
  at <- which(pieces$chrom==chr)
  p <- pieces[at]
  ranges <- GenomicRanges::GRanges(chr,IRanges::IRanges(p$start+1L,p$end+1L))
  extra <- Rsamtools::scanFa(fasta,param=ranges)
  actual <- Biostrings::subseq(extra,start=1L,width=p$width)
  mask <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(chr,".rds")))
  result <- data.table(row=at,GC=as.integer(Biostrings::letterFrequency(actual,"GC")),
              CG=Biostrings::vcountPattern("CG",extra,fixed=TRUE),hidden=hidden_bases(mask,p$start,p$end),
              unresolved=as.integer(Biostrings::letterFrequency(actual,"N")))
  for (track in tracks) {
    values <- read_track(chr,track,bins)
    area <- signal_mean(values,p$start,p$end)*p$width
    result[,(track):=area]
  }
  cat(chr,nrow(p),"coding intervals\n")
  result
}
measured <- parallel::mclapply(autos,measure_coding,mc.cores=workers)
if (any(vapply(measured,inherits,TRUE,"try-error"))) stop("Inspect chromosome measurements")
parts <- rbindlist(measured)[order(row)]
stopifnot(all(parts$row==seq_len(nrow(pieces))))
saveRDS(cbind(pieces,parts),file.path(out,"coding_piece_areas.rds"))

# 29mp01.3  Pool numerators before dividing by retained bp ----
fields <- c("GC","CG","hidden","unresolved",tracks)
sums <- rowsum(as.matrix(parts[,..fields]),index)
signal <- as.data.table(sums/genes$retained_bp)
stopifnot(all(signal$hidden+signal$unresolved<=1+1e-8),all(signal$GC>=0 & signal$GC<=1),
          all(signal$CG>=0 & signal$CG<=.5),min(as.matrix(signal[,..tracks]))>=0)
original <- as.data.table(read_panel("genes","body"))
complete <- which(genes$retained_bp==genes$gene_bp)
j <- match(genes$id[complete],original$ensembl)
reference <- as.matrix(original[j,..tracks])
gap <- abs(as.matrix(signal[complete,..tracks])-reference)
stopifnot(all(gap<=5e-7+4e-6*abs(reference)))
cat(length(j),"complete genes and",length(tracks),"tracks, maximum difference",max(gap),"\n")

# 29mp01.4  Retain unpaired genes outside RNA-dependent comparisons ----
# Use the nominal controls from each stage, regardless of RNA
# response, with half a normalized fragment before taking logs.
meta <- fread(inputs[4L])
quant <- fread(inputs[5L],dec=".")
stopifnot(!anyDuplicated(quant$gene_id),setequal(meta$accession,setdiff(names(quant),"gene_id")))
paired <- which(genes$paired_rna)
r <- match(genes$id10[paired],quant$gene_id)
stopifnot(!anyNA(r),!anyDuplicated(r))
for (age in c("p12","adult")) {
  ids <- meta[condition=="ctrl" & stage==age,accession]
  values <- as.matrix(quant[r,..ids])
  stopifnot(ncol(values)==if (age=="p12") 5L else 7L,min(values)>=0)
  signal[paired,(paste0(age,"_RNA_ctrl")):=rowMeans(log2(values+.5))]
}
basis <- cbind(genes[,.(id,retained_bp)],signal)
write_precise(genes[paired_rna==FALSE,.(id,chrom,name,id10)],file.path(out,"unpaired_genes.tsv"))
write_precise(basis,file.path(out,"me1_predictor_basis.tsv.gz"))
write_precise(data.table(path=inputs,size=file.size(inputs),sha256=fingerprint(inputs)),
              file.path(out,"me1_predictor_sources.tsv"))
cat("Saved",nrow(genes),"coding measurements and",length(paired),"RNA matches in",out,"\n")
