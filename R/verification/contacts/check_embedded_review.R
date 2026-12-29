# Rscript verification/contacts/check_embedded_review.R from research/R
# Inspect the original documents and test the numerical values embedded
# in additional command listings. The full studies have separate checks.
source("verification/contacts/compare.R")
folder <- "verification/contacts"
registry <- fread(file.path(folder,"embedded_review.tsv"),quote="")
indicators <- fread("verification/embedded_code.tsv",quote="")
reference <- fread("verification/reference_files.tsv",quote="")
stopifnot(!anyDuplicated(registry$source),all(file.exists(registry$section)),
          all(registry$source %in% indicators$source))
rows <- indicators[source %in% registry$source]
rows[,verified:=FALSE]
for(path in registry$source) {
  index <- which(rows$source==path)
  file <- file.path("..",path)
  stopifnot(digest::digest(file=file,algo="sha256")==reference[source==path,sha256])
  text <- readLines(file,warn=FALSE)
  for(i in index) {
    target <- if(rows$indicator[i]=="here document") "<<" else rows$indicator[i]
    set(rows,i,"verified",grepl(target,text[rows$line[i]],fixed=TRUE))
  }
}
stopifnot(all(rows$verified))
write_precise(rows,file.path(folder,"embedded_lines.tsv"))
print(registry[, .N,by=classification])

# The initial audit asserted a label reversal without changing any
# biological or numeric field. The later checker also inspected digests.
checks <- list()
labels <- fread("33_compartments/tables/direction_summary.tsv")
earlier <- fread("../reviews/audit_contacts/archive/direction_summary.tsv")
check_fields <- setdiff(names(earlier),"source_direction")
stopifnot(all(labels$source_direction!=labels$revised_direction),
          all(labels$source_direction==earlier$source_direction))
checks$direction <- check_columns(labels,earlier,"initial 4G reversal",fields=check_fields,
    exact=c("n_bins","n_peaks","n_mixed","n_positive_PC1"),relative=5.01e-10)
paths <- fread(file.path(folder,"31q9_paths.tsv"))
stopifnot(all(paths$present),all(paths$now_bytes>0))

# Match the expected call counts in the verifier's seven commands.
audit <- "../reviews/opus_audit"
text <- readLines(file.path(audit,"align_filters/verify/README.md"))
launches <- grep("^OMP_NUM_THREADS=1 .*db_harness[.]R .*#",text,value=TRUE)
test <- sub("^.* 1?5? ?((p12|ring1b)_sum(TRUE|FALSE)_q[0-9]+(_dedup)?).*$","\\1",launches)
calls <- as.integer(gsub(",","",sub(".*# (gate: )?([0-9,]+).*","\\2",launches)))
expected <- data.table(test,calls)
stopifnot(nrow(expected)==7,!anyNA(expected))
checks$fit <- check_columns(fread("91_alignment/tables/native_comparisons.tsv"),
   expected,"seven published DiffBind counts","test")

# The main RNA sweep counted distinct sequences per mate. Retain all
# 28 rows, including empty input files omitted by the placement tool.
sweep <- file.path(audit,"genotype_sweep_dna_hic_rna")
counts <- fread(file.path(sweep,"logs/cre_rna_distinct.log"),header=FALSE,
                col.names=c("file","raw25","distinct25"))
counts[,library:=sub("_[12][.]cre[.]txt$","",file)]
counts[,mate:=as.integer(sub("^.*_([12])[.]cre[.]txt$","\\1",file))]
summary <- fread("90_genotype/tables/cre_by_mate.tsv")
checks$mates <- check_columns(summary,counts,"per-mate Cre counts and identities",
     c("library","mate"),fields=c("raw25","distinct25"))
placement <- fread("90_genotype/tables/cre_placement.tsv")
placed <- placement[,.(raw22=.N),by=.(library,mate)]
checks$accepted <- check_columns(placed,summary[raw22>0],"nonempty 22-mer placements",
     c("library","mate"),fields="raw22")

# The first Cooler invocation stopped during import. The later thread
# lock workaround is verified at every sampled pixel block in 39w2b.
log <- readLines(file.path(audit,"astra_trans/logs/verify_cooler_attempt1_failed_shm.log"))
stopifnot(any(grepl("lock = Lock()",log,fixed=TRUE)),any(grepl("Errno 30",log,fixed=TRUE)),
          any(log=="exit 1"),all(fread(file.path(folder,"39w2b.tsv"))$failures==0))
write_comparisons(checks,"embedded_claims.tsv")
