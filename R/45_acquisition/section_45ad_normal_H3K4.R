# 45_acquisition/section_45ad_normal_H3K4.R
# Which Parmar cerebellar libraries could supply a normal H3K4 reference?
# Unit: one SRA library, then one library mapped to one assembly.
# Inputs: local ENA and XML releases, 20a samples, fastp records and the
# eight retained H3K4me3 alignments from the two versions of mm10.
# Outputs: 45_acquisition/normal/{H3K4me*_metadata,H3K4me3_samples,
# fragments_by_chrom,run_aliases}.tsv. Working directory: research/R
# Rscript 45_acquisition/section_45ad_normal_H3K4.R

source("45_acquisition/parmar_metadata.R")
source("shared/formats.R")
normal <- "45_acquisition/normal"
dir.create(normal,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
site <- file.path(work,"retained/acquisition/normal")
records <- "../investigations/acquisition/results/normal"
lab <- read.delim("20_fragments/tables/public_metadata.tsv",na.strings="NA")
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[paste0("chr",1:19)]
indices <- c(lab=Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),
             full=file.path(work,"reference_data/mm10_full/mm10"))
data.table::setDTthreads(1L)
save_table <- function(x,label)
  data.table::fwrite(x,file.path(normal,paste0(label,".tsv")),sep="\t",na="NA")

# 1. Require concordance of read totals, paired files, sex, tissue and
# age across records. The H3K4me1 option was present in the original
# program. Its raw reads and alignment products are absent here.
candidates <- lapply(c("H3K4me3","H3K4me1"),function(mark) {
  x <- parmar_panel(mark)
  stopifnot(!any(x$sample %in% lab$sample_accession),
            !any(x$original1 %in% lab$md51),!any(x$original2 %in% lab$md52))
  save_table(x,paste0(mark,"_metadata"))
  x
})
samples <- candidates[[1]]
print(samples[c("run_accession","public_name","stage","spots","bytes")])
stopifnot(max(samples$spots)<=1e7,max(samples$bytes)<2^30)
# The first metadata attempt required the run alias to end in .bw.
# Two early H3K4me3 run aliases use .bed even though BioSample lists .bw.
aliases <- dplyr::bind_rows(candidates)
aliases$first_check <- aliases$label==aliases$run_label
print(aliases[!aliases$first_check,c("run_accession","label","run_label")])
save_table(aliases[c("run_accession","public_name","label","run_label","first_check")],"run_aliases")

# 2. Recover the number of passing pairs from fastp counters. Verify
# every retained autosomal fragment. The alternative references were
# aligned to the same trimmed bytes in the original run. The discarded
# raw data prevent checking that step anew.
read_alignment <- function(run,assembly,trim) {
  path <- file.path(site,paste0(run,"_",assembly,".parquet"))
  detail <- jsonlite::fromJSON(file.path(records,paste0(run,"_",assembly,".json")))
  metrics <- c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen")
  totals <- colSums(detail$steps[metrics])
  stopifnot(identical(detail$steps$chunk,trim$pairs),detail$run==run,detail$assembly==assembly,
            detail$reference==indices[assembly],totals["all_pairs"]==trim$filtered_pairs,
            all(totals==unlist(detail[metrics])),totals["autosomes"]<=totals["proper"],
            totals["proper"]<=totals["all_pairs"])
  source_hash <- digest::digest(file=path,algo="sha256")
  stopifnot(source_hash==detail$hash)
  f <- read_parquet(path)
  stopifnot(all(f$ch %in% 1:19),all(f$span>0),all(f$left>=0),
            all(f$left+f$span<=sizes[f$ch]),all(f$fwd_r1 %in% 0:1),
            all(order(f$ch,f$left,f$span,f$mapq,f$fwd_r1,method="radix")==seq_len(nrow(f))))
  n <- tabulate(f$ch,nbins=19)
  high <- tabulate(f$ch[f$mapq>=30],nbins=19)
  stopifnot(sum(n)==totals["autosomes"],sum(high)==totals["mapq30"])
  totals["autosomes"] <- sum(n)
  totals["mapq30"] <- sum(high)
  row <- samples[samples$run_accession==run, ]
  result <- data.frame(name=row$public_name,run,assembly,stage=row$stage,rep=row$rep,
        reference=unname(indices[assembly]),filtered=trim$filtered_pairs,raw=row$spots,
        hash=source_hash,bytes=file.size(path),as.list(totals))
  list(summary=result,chrom=data.frame(run,assembly,chrom=names(sizes),n,high))
}
alignments <- list()
for (run in samples$run_accession) {
  trim <- jsonlite::fromJSON(file.path(records,paste0(run,"_trim.json")))
  qc <- trim$summary
  stopifnot(trim$run==run,trim$route=="normalized_sra",qc$before_filtering$total_reads==2*trim$total_pairs,
    qc$before_filtering$total_bases==samples$bases[samples$run_accession==run],
    sum(unlist(trim$filtering))==qc$before_filtering$total_reads,
    qc$after_filtering$total_reads==2*trim$filtered_pairs,trim$filtering$passed_filter_reads==2*trim$filtered_pairs,
    length(trim$hashes)==2*length(trim$pairs))
  for (assembly in names(indices))
    alignments[[paste(run,assembly)]] <- read_alignment(run,assembly,trim)
}
summary <- dplyr::bind_rows(lapply(alignments,"[[","summary"))
by_chr <- dplyr::bind_rows(lapply(alignments,"[[","chrom"))
print(summary[c("name","assembly","filtered","proper","autosomes","mapq30")])
save_table(summary,"H3K4me3_samples")
save_table(by_chr,"fragments_by_chrom")
cat("Saved metadata, original trim diagnostics and recomputed fragment totals in",normal,"\n")
