# Rscript verification/contacts/check_91b.R
source("verification/contacts/compare.R")
source("91_alignment/paired_reads.R")
audit <- "../reviews/opus_audit"
out <- "91_alignment/tables"
libraries <- fread(file.path(out,"alignments.tsv"))
quality <- rbindlist(lapply(libraries$lib,function(id) {
    f <- fread(file.path(out,"bam",paste0(id,".tsv")))
    stopifnot(f$lib==id,digest::digest(file=paired_path(id),algo="sha256")==f$sha256)
    f
}))
stopifnot(!anyDuplicated(quality$lib),all(quality$proper_primary==2*quality$pairs),
          all(quality$input==quality$mapped+quality$unmapped),all(quality$zero_span==0))
quality <- merge(quality,libraries[,.(lib,path,opus)],by="lib")
checks <- list()
# Unrounded, discrete quantities. The 30-library sweep includes a 260430
# control run alone for validation, then 29 remaining jobs.
read_log <- function(name) readLines(file.path(audit,"align_filters/logs",name))
records <- grep("^/data2/.*pairs=",c(read_log("extract_test.log"),read_log("extract_all.log")),value=TRUE)
counts <- fread(text=paste(records,collapse="\n"),sep="\t",header=FALSE)
counts <- counts[,.(path=V1,pairs=as.integer(sub("pairs=","",V2)),cross_pair=as.integer(V4))]
checks$extract <- check_columns(quality[path %in% counts$path],counts,"all 30 BAM extractions",keys="path")
ref <- fread(file.path(audit,"align_filters/results/library_qc.tsv"))
checks$autosomes <- check_columns(quality[lib %in% ref$lib],ref[lib %in% quality$lib,.(lib,pairs=n_pairs_all_chrom,
                                                      auto=n_pairs_autosomal)],"all and autosomal pairs",keys="lib")
# The 32 read-1 checks use the older 260430 pair and two additional P12
# marks. Reconcile by full BAM path, then compare every half-pair count.
records <- c(readLines(file.path(audit,"code_main/logs/bam_fragments_fixed_test.log")),
             readLines(file.path(audit,"code_main/logs/run_fixed_jobs.log")))
raw <- grep(" rows [0-9]+ tlen_pos ",records,value=TRUE)
fixed <- fread(text=paste(raw,collapse="\n"),sep=" ",header=FALSE)
fixed <- fixed[,.(path=V2,auto=V4,all_r1_positive=V6)]
checks$fixed <- check_columns(quality[!is.na(opus)],fixed,"32 read-1 audits",keys="path")
v <- fread(file.path(audit,"upstream/verify/results/retention_chr19.tsv"))
by_chrom <- quality[!is.na(opus),.(bam=path,parquet=paste0(opus,".parquet"),
   A_f66_tlenpos=chr19_r1_positive,B_f66_all=chr19_pairs,C_pairs_any_tlenpos=chr19_pairs,
   S_f66_secsupp=chr19_secondary,A_over_C=chr19_r1_positive/chr19_pairs)]
checks$chr <- check_columns(by_chrom,v,"all chr19 BAM controls",keys=c("bam","parquet"),
        fields=c("A_f66_tlenpos","B_f66_all","C_pairs_any_tlenpos","S_f66_secsupp","A_over_C"),
        tolerance=1e-15,exact=c("A_f66_tlenpos","B_f66_all","C_pairs_any_tlenpos","S_f66_secsupp"))
write_comparisons(checks,"91b.tsv")
