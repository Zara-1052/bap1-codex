# 22_ubiquitin/section_22b_expression.R
# Are quiet bins genic, actively transcribed or far from control H3K27ac?
# Unit: one vM25 gene span assigned to an adult vM10 transcript model,
# then one 50 bp laboratory bin carrying the highest overlapping tier.
# Inputs: 10 RNA estimates, 20a metadata, vM25 spans, control peaks and 22a.
# Outputs: tables/gene_expression_tiers.tsv, candidate and unmatched rows,
# tables/labels/chr*_extra.rds and distance/tertile records.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22b_expression.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/bin_annotations.R")
out <- "22_ubiquitin/tables"
label_dir <- file.path(out,"labels")
rna_dir <- "10_rna/tables"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
genes_bed <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
ac_file <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
control <- fread("20_fragments/tables/public_metadata.tsv")[xml_title == "RNAseq_late_control"]
setorder(control,public_name)
runs <- control$run_accession
stopifnot(nrow(control) == 7L,!anyDuplicated(runs))

# 22b.1  Keep count-based and length-normalized expression separate ----
# Chapter 10 summed transcript TPM by gene. Counts are the DESeq2-normalized
# estimates for the adjusted adult model. Restrict both sets of cut points
# to genes in that model, leaving low or unavailable expression explicit.
genes <- fread(file.path(rna_dir,"salmon_adult_adjusted_genes.tsv"),
               select=c("gene_id","gene_symbol","chrom","start","end","biotype","in_model"))
counts <- fread(file.path(rna_dir,"salmon_adult_adjusted_normalized_counts.tsv"))
tpm <- fread(file.path(rna_dir,"salmon_all_gene_tpm.tsv"))
stopifnot(all(runs %in% names(counts)),all(runs %in% names(tpm)),!anyDuplicated(genes$gene_id),
          !anyDuplicated(counts$gene_id),!anyDuplicated(tpm$gene_id))
genes[, order_v10 := .I]
count_rows <- match(genes$gene_id, counts$gene_id)
tpm_rows <- match(genes$gene_id, tpm$gene_id)
genes[, ctrl_norm := rowMeans(counts[count_rows, ..runs])]
genes[, ctrl_tpm := rowMeans(tpm[tpm_rows, ..runs])]
stopifnot(all(genes$in_model == !is.na(genes$ctrl_norm)))
setnames(genes,c("gene_symbol","start","end"),c("name","start_v10","end_v10"))

# 22b.2  Match by symbol and chromosome, resolving multiple candidates by
# greatest span overlap, then original vM10 order. Keep a symbolic match
# with no overlap as its own category. This is the historical crosswalk.
spans <- read_gene_spans(genes_bed)
spans[, index := .I-1L]
candidates <- merge(spans,genes,by=c("name","chrom"),all.x=TRUE,allow.cartesian=TRUE,sort=FALSE)
candidates[, overlap := pmax(0,pmin(end,end_v10)-pmax(start,start_v10))]
setorder(candidates,index,-overlap,order_v10,na.last=TRUE)
candidates[, chosen := !duplicated(index)]
candidates[, match := fcase(is.na(gene_id),"unmatched",overlap>0,"symbol_chrom_overlap",
                            default="symbol_chrom_no_overlap")]
unresolved <- candidates[is.na(gene_id) | overlap==0 | !chosen]
print(candidates[, .N, by=.(match,chosen)])
print(head(unresolved[, .(chrom,name,start,end,gene_id,overlap,match,chosen)]))
fwrite(candidates,file.path(out,"gene_candidates.tsv.gz"),sep="\t",na="NA")
fwrite(unresolved,file.path(out,"unmatched_genes.tsv.gz"),sep="\t",na="NA")
selected <- candidates[chosen==TRUE, .(chrom,start,end,name,match,gene_id,biotype,in_model,ctrl_norm,ctrl_tpm)]
stopifnot(nrow(selected)==nrow(spans))

# Tier 0 is intergenic, 1 has no match and 2 is outside the RNA model.
# An exact tie at a tertile boundary remains in the lower tier.
included <- which(selected$in_model %in% TRUE)
thresholds <- list()
for (field in c("ctrl_norm","ctrl_tpm")) {
  x <- selected[[field]][included]
  cutoff <- as.numeric(quantile(x,c(1/3,2/3),type=7))
  name <- if (field=="ctrl_norm") "tierN" else "tierT"
  tier <- ifelse(selected$match=="unmatched",1L,2L)
  tier[included] <- 3L + as.integer(x>cutoff[1]) + as.integer(x>cutoff[2])
  set(selected,j=name,value=tier)
  thresholds[[field]] <- data.table(field,n=length(x),lower=cutoff[1],upper=cutoff[2],
                                     at_lower=sum(x==cutoff[1]),at_upper=sum(x==cutoff[2]))
}
print(rbindlist(thresholds))
fwrite(rbindlist(thresholds),file.path(out,"expression_thresholds.tsv"),sep="\t")
fwrite(selected,file.path(out,"gene_expression_tiers.tsv"),sep="\t",na="NA")

# 22b.3  Assign bin-level tiers and nearest control-peak distance ----
# Higher tiers overwrite lower tiers so an overlapping expressed gene
# takes precedence over a silent gene. The distance calculation uses
# the bin center outside peaks and any bin overlap inside peaks.
control_ac <- read_bed(ac_file)
for (chr in mouse_autosomes) {
  n <- length(readRDS(file.path(label_dir,paste0(chr,".rds")))$lab)
  spans_chr <- selected[chrom==chr]
  extra <- list(dac=ac_distance(control_ac[chrom==chr],n))
  for (field in c("tierN","tierT")) {
    answer <- integer(n)
    for (level in 1:5) {
      group <- spans_chr[spans_chr[[field]]==level]
      answer[overlap_bins(group,n)] <- level
    }
    extra[[field]] <- answer
  }
  cat(chr, "distance bands", tabulate(extra$dac+1L,nbins=12L), "\n")
  saveRDS(extra,file.path(label_dir,paste0(chr,"_extra.rds")))
}
cat("Saved assignments and per-bin density strata under",out,"\n")
