# verification/rna/check_97r08_09.R
# Rscript verification/rna/check_97r08_09.R from research/R in mariner_env
# Compare workbook estimates and intervals to 1e-12 absolute plus relative.
# DESeq2 estimates and Wald limits use 1e-9 absolute plus 1e-10 relative,
# independently of whether a number printed to three places is unchanged.
source("shared/precision.R")
source("shared/geo_records.R")
root <- "97_rna_discussion/tables"
original <- "../investigations/rna/tables"
read <- function(folder,stem) read.delim(file.path(folder,paste0(stem,".tsv")),check.names=FALSE)
data <- read(root,"tet_genes")
fits <- read(root,"tet_refits")
sample <- read(root,"tet_strata")
metadata <- subset(read(original,"public_rnaseq_biology"),stage=="adult")
stopifnot(identical(sample[names(metadata)],structure(metadata,row.names=seq_len(nrow(metadata)))) ||
          all(sample[names(metadata)]==metadata))
stopifnot(length(unique(sample$stratum))==5L,all(table(sample$condition)==7L),
          min(sample$age_days)==50L,max(sample$age_days)==126L)
# The archived index names are compared to the new, locally requantified
# transcript export used for the unit check in the worked section.
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
tx <- read(root,"tet_transcripts")
for (run in sample$accession) {
  old <- data.table::fread(file.path(work,"retained/rna/public_salmon",run,"quant.sf"),select="Name")$Name
  fresh <- data.table::fread(file.path("10_rna/quantified",run,"quant.sf"),select="Name")$Name
  stopifnot(identical(old,fresh),all((tx$transcript_id %in% old)==tx$in_index))
}
book <- read(original,"workbook_candidates")
adult <- subset(book,contrast=="adult")
i <- match(data$gene_symbol,adult$gene_symbol)
stopifnot(!anyNA(i),identical(!is.na(data$workbook_lfc),adult$present_in_output[i]))
points <- cbind(data$workbook_lfc,data$workbook_p,data$workbook_q)
ref <- as.matrix(adult[i,c("log2FoldChange","pvalue","padj")])
stopifnot(all(is.na(points)==is.na(ref)),all(abs(points-ref)<1e-12+1e-12*abs(ref),na.rm=TRUE))
age <- read(root,"tet_age")
development <- subset(book,contrast=="young_vs_adult_ctrl")
k <- match(age$gene_symbol,development$gene_symbol)
stopifnot(!anyNA(k),all(abs(age$young_vs_adult_ctrl-development$log2FoldChange[k])<1e-12,na.rm=TRUE))
records <- list(data.frame(test="workbook",rows=nrow(data),max_error=max(abs(points-ref),na.rm=TRUE),
                           changes=0L))
for (route in c("retained","fresh")) for (stage in c("adult","p12")) {
  if (route=="fresh" && stage=="p12") next
  new <- fits[fits$route==route & fits$stage==stage,]
  folder <- if (route=="retained") original else "10_rna/requantified/models"
  source <- read(folder,paste0("salmon_",stage,"_adjusted_genes"))
  idx <- match(new$gene_id,source$gene_id)
  stopifnot(!anyNA(idx),!anyDuplicated(idx),all(new$gene_symbol==source$gene_symbol[idx]),
            all(new$family==sum(is.finite(source$padj))))
  x <- as.matrix(new[c("lfc","se","lo","hi","q")])
  y <- as.matrix(source[idx,c("log2FoldChange","lfcSE","ci95_low_log2","ci95_high_log2","padj")])
  stopifnot(all(abs(x-y)<1e-9+1e-10*abs(y)))
  records[[length(records)+1L]] <- data.frame(test=paste(route,stage),rows=nrow(new),
      max_error=max(abs(x-y)),changes=sum(sign(x[,1])!=sign(y[,1]) | (x[,5]<.05)!=(y[,5]<.05)))
}
# The older HTML note also draws on the independent Section 26 audit.
loss <- read(root,"tko_counts")
raw <- read("../reviews/tet_legacy","diagnostic")
stopifnot(loss$shared==raw$n,loss$apparent_losses==raw$relative_minus_one,
          loss$positive_signal==raw$with_positive_hm,loss$no_floor_finite==raw$with_denominators,
          abs(loss$historical_median-raw$saved_median)<1e-12,abs(loss$no_floor_median-raw$redivided_median)<1e-12)
historical <- "70_purkinje/historical"
t <- read(historical,"tet_ko_gene_signal")
old <- read(file.path(historical,"binary64"),"matched_genes")
label <- old[old$relative_delta_tet== -1,]
actual <- read.delim(file.path(root,"tko_losses.tsv.gz"))
j <- match(actual$gene,t$gene)
stopifnot(!anyNA(j),!anyDuplicated(j),setequal(actual$gene,label$gene),
          all(actual$positive_H==(t$hmc_ko[j]>0)),all(t$ratio_ko[j]==0))
edge <- read(root,"tko_boundary")
stopifnot(nrow(edge)==1L,edge$gene=="Prss38",edge$printed_sum==.01,edge$unrounded_sum<.01,
          edge$without_floor>0,edge$original_rule==0)
records[[length(records)+1L]] <- data.frame(test="TKO positive labels",rows=nrow(actual),max_error=0,changes=0L)
result <- do.call(rbind,records)
print(result)
write_precise(result,"verification/rna/97r08_09.tsv")
