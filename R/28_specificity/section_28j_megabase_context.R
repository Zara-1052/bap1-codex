# 28_specificity/section_28j_megabase_context.R
# Does a quiet-region change track baseline density on other dates?
# Which annotated genes fall in the strongest 1 Mb shifts?
# Unit: one autosomal megabase with at least 200 kb of quiet bins,
# one control-date pair or a vendor gene overlap.
# Inputs: 26a raw counts and 26c regional maps, 28a library depths, and
# 03a gene assignments from the vM25 vendor BED and GTF.
# Outputs: tables/megabase/ disjoint comparisons, the two extreme
# 20-window sets and corrected protein-coding counts.
# Working directory: research/R
# Rscript 28_specificity/section_28j_megabase_context.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/window_features.R")
source("28_specificity/relative_signal.R")
root <- peak_result_dir("28_specificity","tables")
out <- file.path(root,"megabase")
dir.create(out,showWarnings=FALSE)
map <- fread("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz",
             colClasses=list(character="date"))[mark=="H2AK119ubLate" & quiet_bp>=200000L]
samples <- fread(file.path(root,"pools/libraries.tsv"),colClasses=list(character="date"))
ctrl <- samples[genotype=="ctrl"]
counts <- rbindlist(lapply(ctrl$srr,function(id)
    readRDS(file.path("26_background/tables/windows",paste0(id,".rds")))[,.(chrom,mb,n,srr)]))
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
bed <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
vendor <- read_gene_spans(bed)
crosswalk <- fread("03_regions/tables/annotation_crosswalk.tsv.gz")
gtf <- fread("03_regions/tables/all_genes.tsv.gz")

# 28j.1  Reuse the chromosome-bounded map in both versions ----
# These exclusions were already applied on individual chromosomes in
# 26a. The indexing issue in the peak study did not affect these maps.
dates <- sort(unique(map$date))
wide <- dcast(map,chrom+mb+quiet_bp~date,value.var="lr")
wide[,mean_shift:=rowMeans(as.matrix(.SD)),.SDcols=dates]
stopifnot(length(dates)==4L,!anyDuplicated(wide,by=c("chrom","mb")))
estimates <- by_window <- list()
for (a in list(1:2,3:4,c(1L,3L),c(2L,4L))) {
  b <- setdiff(1:4,a)
  ids <- ctrl[date %in% dates[a],srr]
  total <- ctrl[srr %in% ids,sum(readable_total)]
  numerator <- counts[srr %in% ids,.(count=sum(n)),by=.(chrom,mb)]
  paired <- merge(wide,numerator,by=c("chrom","mb"),all.x=TRUE)
  paired[,log_density:=log2_number((count/total)/(quiet_bp/1e6))]
  paired[,held:=rowMeans(.SD),.SDcols=dates[b]]
  paired[,eligible:=is.finite(log_density) & is.finite(held)]
  names <- data.table(density_dates=paste(dates[a],collapse="+"),map_dates=paste(dates[b],collapse="+"))
  values <- paired[eligible==TRUE]
  estimates[[length(estimates)+1L]] <- cbind(names,values[,.(n_bins=.N,pearson=cor(log_density,held),
                                             spearman=cor(log_density,held,method="spearman"))])
  by_window[[length(by_window)+1L]] <- cbind(names,total,paired)
}
print(rbindlist(estimates),digits=12)
write_precise(rbindlist(estimates),file.path(out,"map_vs_density_1mb.tsv"))
write_precise(rbindlist(by_window),file.path(out,"disjoint_pairs.tsv.gz"))

# 28j.2  Keep the earlier gene universe while restoring missing types ----
# The vendor file has no gene_type column. The historical empty-column
# default therefore reported zero coding overlaps in every window. Map
# each vendor row to its exact vM25 GTF record using the one-base end
# relation established in 03a. Exclude ambiguous partial matches.
valid <- crosswalk[end_difference== -1L][order(annotation_row)]
rejected <- crosswalk[is.na(end_difference) | end_difference!= -1L]
write_precise(rejected,file.path(out,"partial_gene_matches.tsv"))
stopifnot(nrow(valid)==nrow(vendor),!anyDuplicated(valid$annotation_row),!anyDuplicated(valid$gene_id))
gene <- gtf[match(valid$gene_id,gene_id)]
stopifnot(!anyNA(gene$gene_type),all(gene$chrom==vendor$chrom),all(gene$start==vendor$start),
          all(gene$end==vendor$end+1L),all(gene$name==vendor$name))
vendor[,c("gene_id","gene_type","gtf_end"):=list(gene$gene_id,gene$gene_type,gene$end)]
print(vendor[, .N,by=gene_type])
regions <- wide[,.(chrom,mb,mean_shift,start=mb*1000000L,end=(mb+1L)*1000000L)]
regions[,n_genes:=interval_counts(regions,vendor)]
# The first summary used a simple random sample of 300 eligible
# megabases despite the genome-wide label. Preserve the original
# RandomState(1) draw and compute the full eligible mean separately.
ordered <- unique(map[,.(chrom,mb)])
stopifnot(identical(ordered$chrom,regions$chrom),all(ordered$mb==regions$mb))
generator <- np$random$RandomState(1L)
draw <- as.integer(reticulate::py_to_r(generator$choice(nrow(ordered),size=300L,replace=FALSE)))+1L
stopifnot(length(unique(draw))==300L)
regions[,sampled:=.I %in% draw]
reference_size <- data.table(rule=c("historical_300","all_eligible"),n=c(length(draw),nrow(regions)),
         mean_genes=c(mean(regions$n_genes[draw]),mean(regions$n_genes)))
print(reference_size)
write_precise(regions[draw],file.path(out,"sampled_megabases.tsv"))
write_precise(reference_size,file.path(out,"gene_denominators.tsv"))
setorder(regions,mean_shift)
extreme <- rbind(head(regions,20L)[,side:="loss"],tail(regions,20L)[,side:="gain"])
records <- members <- list()
for (j in seq_len(nrow(extreme))) {
  x <- extreme[j]
  hits <- vendor[chrom==x$chrom & start<x$end & end>x$start]
  full <- vendor[chrom==x$chrom & start<x$end & gtf_end>x$start]
  stopifnot(nrow(hits)==x$n_genes)
  if(nrow(hits)) members[[j]] <- cbind(mb=x$mb,side=x$side,hits)
  records[[j]] <- x[,.(chrom,mb,side,map_lr=round(mean_shift,3L),n_genes,
       n_Olfr=sum(grepl("^Olfr",hits$name)),n_Vmn=sum(grepl("^Vmn",hits$name)),
       n_Ig=sum(grepl("^Ig[hkl][vdjc]",hits$name)),n_protein_coding=0L,
       example_genes=paste(head(hits$name,6L),collapse=","),
       n_protein_coding_corrected=sum(hits$gene_type=="protein_coding"),
       n_gene_end_sensitivity=nrow(full),mean_shift)]
}
results <- rbindlist(records)
print(results[,.(megabases=.N,changed=sum(n_protein_coding_corrected!=n_protein_coding),
        coding_overlaps=sum(n_protein_coding_corrected),endpoint_changes=sum(n_gene_end_sensitivity!=n_genes)),by=side])
write_precise(results,file.path(out,"extreme_genes.tsv"))
write_precise(regions,file.path(out,"all_megabases.tsv.gz"))
write_precise(rbindlist(members),file.path(out,"overlaps.tsv.gz"))
cat("Saved historical and corrected gene annotations in",out,"\n")
