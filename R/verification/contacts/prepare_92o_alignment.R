# Rscript verification/contacts/prepare_92o_alignment.R
# Extend the private 22/25 as-read replay with the unchanged 91a inputs
# and two earlier alignment measurements. Do not copy any model fits.
suppressPackageStartupMessages(library(data.table))
target <- Sys.getenv("BAP1_ORIGIN_TEST")
stopifnot(file.exists(file.path(target,"22_ubiquitin/tables/library_key.tsv")),
          !dir.exists(file.path(target,"91_alignment")))
paths <- c("91_alignment/filter_counts.R","91_alignment/paired_reads.R",
           list.files("91_alignment","^section_91[cdefij]_",full.names=TRUE),
           file.path("91_alignment/tables",c("libraries.tsv","model_columns.tsv","runs.tsv",
                "overlap/S48mut1_pairs_15_counts.tsv.gz","overlap/S48mut1_pairs_15_summary.tsv")),
           list.files("91_alignment/tables/sites",full.names=TRUE))
for (where in unique(dirname(paths))) dir.create(file.path(target,where),recursive=TRUE,showWarnings=FALSE)
stopifnot(all(file.copy(paths,file.path(target,paths),overwrite=FALSE)))
hash <- vapply(file.path(target,paths),function(f) digest::digest(file=f,algo="sha256"),character(1))
manifest <- paste(hash,paths,sep="  ")
prior <- readLines("verification/contacts/92o_alignment_start.sha256")
stopifnot(setequal(manifest,prior))
cat("Staged and verified",length(paths),"code and input files in",target,"\n")
