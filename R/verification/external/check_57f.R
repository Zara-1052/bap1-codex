# Rscript verification/external/check_57f.R
source("verification/core/compare.R")
source("57_em/strand_model.R")
data.table::setDTthreads(1L)
ref <- "../investigations/em_strands/results"
old <- "../investigations/direction/results"
table <- "56_direction/tables"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
meta <- read_tsv(file.path(ref,"reference_P39.tsv"))
source <- file.path(retained,"em_strands",meta$name)
sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
stopifnot(sha(source)==meta$sha256,sha(file.path(old,"em_panel.parquet"))==meta$registry,
   sha("../investigations/em_strands/join.py")==meta$implementation)
archive <- read_npz(source)
result <- readRDS(file.path(em_tables,"reference_P39.rds"))
tests <- list()
stopifnot(setequal(names(archive),names(result)))
for (key in names(result)) {
  a <- result[[key]]
  b <- archive[[key]]
  stopifnot(identical(dim(a),dim(b)))
  if (!all(a==b)) stop(key," first differing array element ",which(a!=b)[1])
  cat(key,length(a),"exact observations\n")
}
tests$joint <- compare_tables(file.path(em_tables,"links_P39.tsv"),file.path(ref,"links_P39.tsv"),"shared")
roster <- read_tsv(file.path(table,"li_sources.tsv"))
for (label in c("P39","P0")) {
  name <- paste0("counts_li_",label,".tsv")
  tests[[label]] <- compare_tables(file.path(table,name),file.path(old,name),label,c("sample","chrom"))
  version <- read_tsv(file.path(old,paste0("files_li_",label,".tsv")))
  earlier <- read_tsv("../investigations/ring_dna/results/li_counts.tsv")
  i <- match(version$gsm,earlier$gsm)
  labels <- roster[roster$age==label,]
  stopifnot(all(labels$sample==version$gsm),all(version$expected==earlier$source[i]),
            all(version$table==earlier$temporary[i]),all(version$sha256==labels$hash | labels$use_raw))
}
# No archived 'both' registry. Verify the P0 extension against
# a second direct indexing of each retained directional archive.
p0 <- readRDS(file.path(em_tables,"Li0.rds"))
for (i in 1:8) {
  data <- read_npz(file.path(retained,"direction/Li",paste0(li_samples[4+i],".npz")))
  for (ch in 1:19) {
    select <- archive$chrom==ch
    stopifnot(all(p0[select,i,,]==data[[autosomes[ch]]][archive$index[select]+1L,,]))
  }
}
cat(length(p0),"P0 indices verified separately\n")
save_comparison(do.call(rbind,tests),"verification/external/57f.tsv")
