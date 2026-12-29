# 62_mixture_critique/section_62k_map_dyads.R
# Can the developing BS-only counts be recovered at the exact laboratory CpGs?
# Unit    One mm39 CpG dyad and its unique homolog on the mm10 laboratory grid.
# Inputs  62j experiment key, retained UCSC responses and the 68b mm10–mm39 map.
# Outputs 62_mixture_critique/tables/mapped/*.rds, methbase_downloads.tsv, mapped_counts.tsv, mapped_files.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62k_map_dyads.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/public_dyads.R")
folder <- file.path(out,"mapped")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
runs <- read.delim(file.path(out,"laas_runs.tsv"))
tracks <- read.delim(file.path(out,"methbase_tracks.tsv"))
reference <- read.delim(Sys.getenv("BAP1_MM39_TABLE","68_nanopore/tables/mm39.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(setequal(runs$experiment_accession[runs$treatment=="bisulfite-only"],unname(experiments)))

# 1. Reconstruct the original chunks and confirm their physical presence
# before reading any genomic counts. No network request is made.
reference <- reference[match(autosomes,reference$chrom),]
queries <- do.call(rbind,Map(query_intervals,reference$chrom,reference$length))
missing <- queries[!file.exists(file.path(public_files,"ucsc",queries$file)),]
if (nrow(missing)) {
  print(head(missing))
  stop("Missing ",nrow(missing)," retained API responses")
}
print(head(queries[c("age","experiment","chrom","lo","hi","file")]))
cat(nrow(queries),"two-track queries represented\n")

# 2. Decode both ages at each chromosome and verify all reference positions,
# including explicit zero coverage. Map the positive-depth numerators and
# denominators without combining age groups or imputing unmatched positions.
measured <- parallel::mclapply(seq_along(autosomes),function(i) {
  map_ages(autosomes[i],reference$length[i],reference$cg[i],tracks,folder)
},mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(measured,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",measured[[bad[1]]])
combined <- function(field) do.call(rbind,lapply(measured,"[[",field))
metadata <- combined("sources")
metadata <- metadata[match(queries$file,metadata$file),]
stopifnot(identical(metadata$file,queries$file),!anyDuplicated(metadata$file),all(metadata$integer_failures==0))
mapped <- combined("counts")
print(aggregate(cbind(autosomal_dyads,all_calls,modified,n_mapped,mapped_five)~age,mapped,sum))
write_precise(metadata,file.path(out,"methbase_downloads.tsv"))
write_precise(mapped,file.path(out,"mapped_counts.tsv"))
write_precise(combined("files"),file.path(out,"mapped_files.tsv"))
cat("Saved complete dyad counts to",folder,"\n")
