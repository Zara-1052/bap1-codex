# 65_gst_runs/section_65gd01_peak_annotation.R
# Could changes in peak-to-gene annotation account for apparent differences between releases?
# Unit    A complete February window or August peak with its genomic key and reported order.
# Inputs  Both adult DiffBind tables and installed mm10 ChIPseeker resources.
# Outputs 65_gst_runs/tables/ annotation_{sample,feb,aug}.rds, annotation_gate.tsv,
#         annotation_agreement.tsv, annotation_differences.tsv.gz and aug_gst_symbols.txt.
# From research/R on EC2 with mariner_env and its astra-R library run
# Rscript 65_gst_runs/section_65gd01_peak_annotation.R

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(org.Mm.eg.db)
  library(GenomicRanges)
})
source("65_gst_runs/input_tables.R")
packages <- c("ChIPseeker","TxDb.Mmusculus.UCSC.mm10.knownGene","org.Mm.eg.db")
print(vapply(packages,function(x) as.character(packageVersion(x)),""))
feb <- read.delim(table_file("feb"),quote="",check.names=FALSE)
aug <- read.delim(table_file("aug"),quote="",check.names=FALSE)
seed <- 20261219L
annotation_db <- TxDb.Mmusculus.UCSC.mm10.knownGene
fields <- c("SYMBOL","geneId","distanceToTSS","annotation","transcriptId","geneStart","geneEnd")
stopifnot(!anyDuplicated(feb[key]),!anyDuplicated(aug[key]))

# 1. Keep the original closed start and end. The reference transcript
# database and a ±3 kb TSS region define the annotation. Return rows
# to the incoming order before any nearest-peak tie is resolved.
annotate <- function(d) {
  x <- GRanges(d$seqnames,IRanges(d$start,d$end),strand="*")
  mcols(x) <- d[c("Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR")]
  result <- annotatePeak(x,TxDb=annotation_db,tssRegion=c(-3000L,3000L),
                         annoDb="org.Mm.eg.db",verbose=FALSE)
  peaks <- as.data.frame(result)
  j <- match(peak_key(d),peak_key(peaks))
  if (anyNA(j)) {print(head(d[is.na(j),key]));stop("Missing peak assignments")}
  stopifnot(!anyDuplicated(j),length(j)==nrow(peaks))
  cat(length(j),"peaks,",sum(j!=seq_along(j)),"returned out of order\n")
  peaks[j,]
}
compare_assignments <- function(ref,updated,label) {
  tests <- lapply(fields,function(field) {
    a <- as.character(ref[[field]])
    b <- as.character(updated[[field]])
    both <- !is.na(a) & !is.na(b)
    same <- (both & a==b) | (is.na(a) & is.na(b))
    # The source counted double-missing SYMBOL as agreement,
    # but only compared paired observations for the other fields.
    eligible <- if(field=="SYMBOL") rep(TRUE,nrow(ref)) else both
    data.frame(collection=label,field,n=nrow(ref),eligible=sum(eligible),
         missing_before=sum(is.na(a)),missing_after=sum(is.na(b)),agree=mean(same[eligible]),
         different=sum(!same),common_differences=sum(both & !same))
  })
  do.call(rbind,tests)
}

# 2. Repeat the original 20,000-window annotation check before the
# complete runs. Sampling is in February file order and without
# replacement. Preserve the source row numbers for inspection.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(seed)
chosen <- sort(sample(nrow(feb),20000L))
gate <- annotate(feb[chosen,])
gate$source_row <- chosen
initial <- compare_assignments(feb[chosen,],gate,"sample")
print(initial)
saveRDS(gate,file.path(run_tables,"annotation_sample.rds"))
write_precise(initial,file.path(run_tables,"annotation_gate.tsv"))

# 3. The sample comparison cannot substitute for a full annotation.
# Use August itself for the list of tested symbols. Check the
# February assignments separately for all peaks and for the same
# 20,000 after annotation in full context.
augmented <- annotate(aug)
augmented$source_row <- seq_len(nrow(aug))
stopifnot(!is.unsorted(augmented$FDR))
assigned <- sort(unique(na.omit(as.character(augmented$SYMBOL))),method="radix")
writeLines(assigned,file.path(run_tables,"aug_gst_symbols.txt"))
saveRDS(augmented,file.path(run_tables,"annotation_aug.rds"))
cat(length(assigned),"distinct assigned August symbols\n")
complete <- annotate(feb)
complete$source_row <- seq_len(nrow(feb))
saveRDS(complete,file.path(run_tables,"annotation_feb.rds"))
agreement <- rbind(initial,compare_assignments(feb,complete,"all February"),
       compare_assignments(feb[chosen,],complete[chosen,],"same sample after complete annotation"))
print(agreement)
write_precise(agreement,file.path(run_tables,"annotation_agreement.tsv"))
changed <- vapply(fields,function(field) {
  a <- as.character(feb[[field]])
  b <- as.character(complete[[field]])
  is.na(a)!=is.na(b) | (!is.na(a) & !is.na(b) & a!=b)
},logical(nrow(feb)))
index <- which(rowSums(changed)>0)
before <- feb[index,fields]
after <- complete[index,fields]
names(after) <- paste0("new_",fields)
details <- data.frame(source_row=index,feb[index,key],before,after)
write_precise(details,file.path(run_tables,"annotation_differences.tsv.gz"))
cat("Saved all peak assignments and",nrow(details),"changed records in",run_tables,"\n")
print(sessionInfo())
