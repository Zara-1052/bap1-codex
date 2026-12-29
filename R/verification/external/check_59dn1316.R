# Rscript verification/external/check_59dn1316.R
source("59_cerebellar_dnmt/converted_fragments.R")
source("verification/external/cerebellar_checks.R")
folder <- file.path(dirname(recovery),Sys.getenv("D59_ALIGNMENT","mapped_checks"))
checks <- list()
# Only names, provenance, MD5 and bytes can be recovered from the
# archived metadata. A missing FASTQ has no newly verified SHA-256.
original <- read_tsv(file.path(cerebellar_reference,"raw_inputs.tsv"))
registry <- read_tsv(file.path(dnmt_raw,"registry.tsv"))
fields <- setdiff(names(original),"sha256")
checks$manifest <- compare_tables(registry[fields],original[fields],"sequencing metadata",c("run","mate"))
stopifnot(all(is.na(registry$sha256)==!registry$present),
          all(registry$sha256[registry$present]==original$sha256[registry$present]))
files <- read_tsv(file.path(dnmt_raw,"reference_files.tsv"))
log <- readLines(file.path(study_archive,"logs/raw_map.log"))
stopifnot(any(endsWith(log,paste(files$sha256,collapse=" "))))
contigs <- read_tsv(file.path(dnmt_raw,"contig_checks.tsv"))
stopifnot(nrow(contigs)==66,all(autosomes %in% contigs$chrom))

# Compare the two independently generated sets of reads in full.
# The C++ reference program was rebuilt with its original flags and
# tested on these exact synthetic and logged pairs in isolation.
fixture <- readRDS(file.path(dnmt_raw,"fixture.rds"))
stopifnot(fixture$template==readLines(file.path(folder,"fixture.fa"))[2])
reads <- lapply(1:2,function(j) {
  h <- gzfile(file.path(folder,paste0("fixture_",j,".fastq.gz")),"rt")
  on.exit(close(h))
  parse_mate(readLines(h))
})
checks$fixture_reads <- compare_tables(fixture$pairs,pair_reads(reads[[1]],reads[[2]],"fixture"),
         "fixture mate sequences and qualities","fragment")
for (name in c("synthetic","logged")) {
  suffix <- if (name=="synthetic") "fixture" else "first_pairs"
  counts <- read_tsv(file.path(dnmt_raw,paste0(name,"_counts.tsv")))
  ref <- read_tsv(file.path(folder,paste0(suffix,".tsv")))
  checks[[name]] <- compare_tables(counts,ref,paste(name,"stages"),c("run","filter"))
  calls <- read_tsv(file.path(dnmt_raw,paste0(name,"_calls.tsv")))
  actual <- dplyr::bind_rows(lapply(unique(ref$run),function(run) {
    tab <- read_tsv(file.path(folder,paste0(run,"_cg.tsv.gz")))
    if (!nrow(tab)) return(NULL)
    if (name=="logged") tab$run <- run
    tab
  }))
  checks[[paste(name,"calls")]] <- compare_tables(calls,actual,paste(name,"ordered CG calls"))
}
cat(sum(registry$present),"of eight complete mates, four logged pairs and eleven fixture pairs checked\n")
save_comparison(do.call(rbind,checks),"verification/external/59dn1316.tsv")
