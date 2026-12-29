# Rscript verification/rna/check_10hi.R from research/R in cleave
# Run replay_10_parse.R first. The same R tools and inputs permit an
# exact byte test of all outputs from the recorded earlier expression.
# Compare the sensitivity table and every threshold change independently.
source("shared/precision.R")
source("verification/core/compare.R")
data.table::setDTthreads(1L)
replay <- Sys.getenv("RNA_PARSE_REPLAY",file.path(Sys.getenv("TMPDIR"),"salmon_parsed"))
out <- "verification/rna"
chapter <- "10_rna/historical"
ordinary <- "10_rna/tables"
sha <- function(file) digest::digest(file=file,algo="sha256")
routes <- c(all=18L,p12=7L,adult=7L)

# Changing the selected cohort used to leave full and age-specific
# model filenames identical. Map each result by cohort before checking.
recovered <- lapply(names(routes),function(route) {
  earlier <- file.path(replay,route)
  files <- list.files(earlier,pattern="^salmon_")
  stopifnot(length(files)==routes[[route]])
  today <- if (route=="adult") file.path(chapter,"adult_import") else ordinary
  current <- if (route=="all") sub("^salmon_p12_","salmon_p12_all_import_",files) else files
  original <- file.path(earlier,files)
  generated <- file.path(today,current)
  stopifnot(all(file.exists(generated)))
  data.frame(route,earlier=files,mapped=generated,bytes=file.size(generated),
       parsed_sha256=vapply(original,sha,"",USE.NAMES=FALSE),
       translated_sha256=vapply(generated,sha,"",USE.NAMES=FALSE))
})
hashes <- do.call(rbind,recovered)
hashes$identical <- hashes$parsed_sha256==hashes$translated_sha256
hashes$reused_name <- duplicated(hashes$earlier) | duplicated(hashes$earlier,fromLast=TRUE)
write_precise(hashes,file.path(out,"10h_replay.tsv"))
print(with(hashes,table(route,identical,reused_name)))
if (!all(hashes$identical)) {
   print(hashes[!hashes$identical,])
   stop("Inspect changed files")
}

# Reconstruct the imputed cells from the serialized files created
# by the isolated original. Every reported difference is separate minus joint.
read_old <- function(route,age,name) read.delim(file.path(replay,route,
     paste0("salmon_",age,"_",name,".tsv")),check.names=FALSE)
combined <- read_old("all","all","gene_effective_lengths")
counts <- read_old("all","all","estimated_gene_fragments")
tpm <- read_old("all","all","gene_tpm")
checks <- list()
long <- read.delim(file.path(chapter,"import_differences.tsv.gz"))
library <- read.delim(file.path(chapter,"import_lengths.tsv"))
thresholds <- read.delim(file.path(chapter,"import_summary.tsv"))
decisions <- read.delim(file.path(chapter,"import_decisions.tsv"))
tested <- read.delim(file.path(chapter,"import_responses.tsv.gz"))
stopifnot(!anyDuplicated(long[c("accession","gene_id")]),!anyDuplicated(tested[c("stage","design","gene_id")]))
for (age in c("p12","adult")) {
  separate <- read_old(age,age,"gene_effective_lengths")
  molecules <- read_old(age,age,"estimated_gene_fragments")
  abundance <- read_old(age,age,"gene_tpm")
  cols <- names(separate)
  stopifnot(identical(counts[cols],molecules),identical(tpm[cols],abundance),
            identical(combined$gene_id,separate$gene_id))
  contrast <- as.matrix(separate[-1])-as.matrix(combined[cols[-1]])
  at <- which(contrast!=0,arr.ind=TRUE)
  target <- data.frame(accession=cols[at[,2]+1L],gene_id=separate$gene_id[at[,1]],delta_length=contrast[at])
  stopifnot(all(as.matrix(tpm[cols[-1]])[at]==0))
  x <- long[long$stage==age,]
  stopifnot(all(x$tpm==0 & x$delta_count==0 & x$delta_tpm==0))
  checks[[age]] <- compare_tables(x[names(target)],target,paste(age,"zero TPM lengths"),
                   c("accession","gene_id"),"delta_length",1e-11)
  stopifnot(all(library$changed_lengths[match(cols[-1],library$accession)]==colSums(contrast!=0)))
  for (design in c("adjusted","unadjusted")) {
    a <- read_old("all",age,paste0(design,"_genes"))
    b <- read_old(age,age,paste0(design,"_genes"))
    stopifnot(identical(a$gene_id,b$gene_id),identical(a$in_model,b$in_model))
    zero <- function(d) !is.na(d$padj) & d$padj<.05
    fold <- function(d) zero(d) & abs(d$log2FoldChange)>log2(1.5)
    changed <- (zero(a)!=zero(b)) | (fold(a)!=fold(b))
    record <- decisions[decisions$stage==age & decisions$design==design,]
    result <- tested[tested$stage==age & tested$design==design,]
    stopifnot(identical(a$gene_id[changed],record$gene_id),
              identical(zero(a),result$hit_joint),identical(zero(b),result$hit_separate),
              identical(fold(a),result$fold_joint),identical(fold(b),result$fold_separate))
    report <- thresholds[thresholds$stage==age & thresholds$design==design,]
    stats <- data.frame(genes=nrow(a),tested=sum(a$in_model),eligibility_changes=sum(a$in_model!=b$in_model),
      effect_missing=sum(is.na(a$log2FoldChange)!=is.na(b$log2FoldChange)),
      q_missing=sum(is.na(a$padj)!=is.na(b$padj)),
      effect_changes=sum(a$log2FoldChange!=b$log2FoldChange,na.rm=TRUE),
      largest_log2=max(abs(b$log2FoldChange-a$log2FoldChange),na.rm=TRUE),
      largest_q=max(abs(a$padj-b$padj),na.rm=TRUE),
      sign_changes=sum(sign(a$log2FoldChange)!=sign(b$log2FoldChange),na.rm=TRUE),
      hits_joint=sum(zero(a)),hits_separate=sum(zero(b)),hits_fold_joint=sum(fold(a)),
      hits_fold_separate=sum(fold(b)),gained=sum(zero(b) & !zero(a)),lost=sum(zero(a) & !zero(b)),
      fold_call_changes=sum(fold(a)!=fold(b)))
    checks[[paste(age,design)]] <- compare_tables(report[names(stats)],stats,paste(age,design),
       numeric_fields=c("largest_log2","largest_q"),atol=1e-13)
    age_name <- if (age=="adult") age else "early"
    equal <- read.delim(file.path("10_rna/equal_samples",paste0(age_name,"_",design,"_full.tsv")))
    observed <- subset(a,in_model)
    j <- match(observed$gene_id,equal$gene_id)
    stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(equal),
         all(zero(observed)==zero(equal)[j]),all(fold(observed)==fold(equal)[j]))
  }
}
print(thresholds)
save_comparison(do.call(rbind,checks),file.path(out,"10hi.tsv"))
