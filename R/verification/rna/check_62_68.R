# From research/R in mariner_env after 62j and 62k in the fresh directory
# Rscript verification/rna/check_62_68.R
source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/public_dyads.R")
linked <- "verification/rna/iterations/62_68"
ref <- "68_nanopore/tables"
expected <- list(reference=file.path(work,"scratch/nanopore/reference"),
                 map=file.path(work,"retained/nanopore/map"))
dirs <- list(reference=reference_dir,map=map_dir)
info <- list(reference=read.delim(file.path(ref,"mm39.tsv")),map=read.delim(file.path(ref,"mapping.tsv")))
inputs <- arrays <- list()
for (chr in autosomes) {
  paths <- paste0(chr,c(".rds",".npz"))
  for (source in names(dirs)) {
    file <- file.path(dirs[[source]],paths[1])
    recorded <- info[[source]]
    stopifnot(sha(file)==recorded$sha256[match(chr,recorded$chrom)])
    fields <- if (source=="reference") "cg" else c("pos10","pos39","strand")
    new <- readRDS(file)
    old <- read_npz(file.path(expected[[source]],paths[2]),fields)
    for (key in fields) {
      stopifnot(length(new[[key]])==length(old[[key]]),identical(dim(new[[key]]),dim(old[[key]])))
      inputs[[paste(chr,key)]] <- data.frame(chrom=chr,field=key,entries=length(new[[key]]),
        unequal=sum(new[[key]]!=old[[key]]),new=typeof(new[[key]]),supplied=typeof(old[[key]]))
    }
  }
  old <- readRDS(file.path(out,"mapped",paths[1]))
  new <- readRDS(file.path(linked,"mapped",paths[1]))
  stopifnot(identical(names(old),names(new)))
  for (key in names(old)) {
    stopifnot(identical(dim(old[[key]]),dim(new[[key]])),identical(dimnames(old[[key]]),dimnames(new[[key]])),
              length(old[[key]])==length(new[[key]]))
    arrays[[paste(chr,key)]] <- data.frame(chrom=chr,field=key,entries=length(old[[key]]),
          unequal=sum(new[[key]]!=old[[key]]),same_object=identical(new[[key]],old[[key]]))
  }
}
inputs <- do.call(rbind,inputs)
arrays <- do.call(rbind,arrays)
write_precise(inputs,"verification/rna/62_68_inputs.tsv")
write_precise(arrays,"verification/rna/62_68_outputs.tsv")
print(aggregate(cbind(entries,unequal)~field,inputs,sum))
print(aggregate(cbind(entries,unequal)~field,arrays,sum))
files <- setdiff(list.files(linked,pattern="[.]tsv$"),"mapped_files.tsv")
paired <- data.frame(file=files,identical=unname(tools::md5sum(file.path(out,files)))==
                        unname(tools::md5sum(file.path(linked,files))))
print(paired)
write_precise(paired,"verification/rna/62_68_tables.tsv")
stopifnot(!any(inputs$unequal),!any(arrays$unequal),all(paired$identical))
