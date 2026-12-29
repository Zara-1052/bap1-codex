# 29_takei/section_29t00_sources.R
# Which normal adult cerebellar data were available for the spatial comparison?
# Unit is one source file in the retained repository or one archive receipt.
# Inputs are the stored source manifests, files, pointers and deposit receipts.
# Outputs are tables/tree.tsv, sources.tsv, mrna_source.tsv and deposits.tsv.
# Working directory is research/R
# Rscript 29_takei/section_29t00_sources.R

library(data.table)
source("29_takei/spatial_inputs.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
study <- file.path(work,"retained/polycomb/takei")
out <- "29_takei/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
repo <- "CaiGroup/dna-seqfish-plus-multi-omics"
commit <- "a1c4c0c6ce1b100046daba8ca9bccf7a40eb3601"
tissue <- "data/cerebellum"
experiment <- "data/experimental-resource"
scripts <- "scripts/downstream_analysis"
annotation <- "data/annotation"
ensembles <- file.path(tissue,"IF_ensemble")
fraction_path <- paste0(ensembles,"_fraction")

# 29t00.1  Distinguish the source revision from its file tree ----
# Two API responses describe the same tree. The first response names
# the requested revision. The second names its nested tree object.
first <- jsonlite::read_json(file.path(study,"tree.json"),simplifyVector=TRUE)
root <- jsonlite::read_json(file.path(study,"root.json"),simplifyVector=TRUE)
revision <- jsonlite::read_json(file.path(study,"commit.json"))
stopifnot(!first$truncated,!root$truncated,identical(revision$sha,commit),
          identical(root$sha,revision$commit$tree$sha),identical(first$sha,commit),
          identical(root$tree,first$tree))
catalog <- as.data.table(first$tree)[type=="blob"]
stopifnot(!anyDuplicated(catalog$path))
print(catalog[,.(files=.N,bytes=sum(size)),by=.(category=sub("/.*","",path))])
write_precise(catalog,file.path(out,"tree.tsv"))

# 29t00.2  Select the actual cell, locus and ensemble inputs ----
sources <- c("annotation.csv"=file.path(annotation,"LC1-100k-25kb-100kb-200kb-paint-mm10-annotation.csv"),
  "bin_metadata.csv"=file.path(annotation,"LC1-100k-09022022-mm10-200kb-meta.csv"),
  "locus_metadata.csv"=file.path(annotation,"LC1-100k-09022022-mm10-25kb-meta.csv"),
  "clustering.csv"=file.path(tissue,"clustering/100k-002-001-cerebellum_mRNA_cluster_nuc_vol_filtered.csv"),
  "imaging.xlsx"=file.path(experiment,"sequential immunofluorescence/cerebellum-replicate1-IF-DNAFISH-imaging-order.xlsx"),
  "validation.md"=file.path(experiment,"validation-experiment/Readme.md"),
  "validation_median.csv"=file.path(experiment,"validation-experiment/mouse-cerebellum-validation-median-Z-score-results.csv"),
  "long_gene.ipynb"=file.path(scripts,"Long_gene_polII_rna_intron.ipynb"),
  "compartment.ipynb"=file.path(scripts,"IF_based_AB_compartment_calculation.ipynb"),
  "peaks.ipynb"=file.path(scripts,"Peak_correlation.ipynb"),
  "peak_detection.source"=file.path(scripts,"peak_detection.py"),
  "rna_spatial.ipynb"=file.path(scripts,"PolII_spk_differential_association.ipynb"),
  "clustering.h5ad"=file.path(tissue,"clustering/100k-002-001-cerebellum-mRNA-clustering-0430.h5ad"))
for (cluster in names(ensemble)) {
  id <- ensemble[[cluster]]
  sources[paste0(tolower(id),".csv")] <- file.path(fraction_path,
          paste0("070224_IF_markers_frac_thresh1.5_200kb_binned_",id,".csv"))
  sources[paste0("edge_",tolower(id),".csv")] <- file.path(fraction_path,
          paste0(id,"_by_frac_n_per_dist(um)_200kb.csv"))
  sources[paste0("leiden_",cluster,".csv")] <- file.path(ensembles,
          paste0("IF_markers_median_200kb_binned_cerebellum_leiden_",cluster,".csv"))
}
stopifnot(all(sources %in% catalog$path))

# A Git LFS pointer contains the expected checksum and size. Verify
# the object that indexes the pointer and then the actual unwrapped data.
source_proof <- function(name) {
  source <- sources[[name]]
  i <- match(source,catalog$path)
  local <- file.path(study,name)
  pointer <- paste0(local,".git")
  large <- file.exists(pointer)
  blob <- if (large) pointer else local
  size <- file.size(blob)
  bytes <- readBin(blob,"raw",n=size)
  header <- c(charToRaw(paste0("blob ",size)),as.raw(0))
  sha <- digest::digest(c(header,bytes),algo="sha1",serialize=FALSE)
  stopifnot(size==catalog$size[i],sha==catalog$sha[i])
  digest <- sha256(local)
  clean_path <- gsub("%2F","/",utils::URLencode(source,reserved=TRUE),fixed=TRUE)
  raw <- paste("https://raw.githubusercontent.com",repo,commit,clean_path,sep="/")
  url <- raw
  if (large) {
    text <- readLines(pointer)
    stopifnot(grepl("^version https://git-lfs.github.com/spec/v1",text[1L]),
              sub("^oid sha256:","",text[2L])==digest,
              as.numeric(sub("^size ","",text[3L]))==file.size(local))
    url <- paste("https://media.githubusercontent.com/media",repo,commit,clean_path,sep="/")
  }
  data.table(commit=commit,source_path=source,git_sha=sha,raw_url=raw,download=url,
             file=name,bytes=file.size(local),sha256=digest)
}
records <- rbindlist(lapply(names(sources),source_proof))
write_precise(records[file!="clustering.h5ad"],file.path(out,"sources.tsv"))
write_precise(records[file=="clustering.h5ad"],file.path(out,"mrna_source.tsv"))

# 29t00.3  Separate deposit receipts from files available now ----
# No transfer is performed. Only the readme and two DNA archives were
# received in this branch. The two raw DNA archives were later retired.
deposit <- data.table(name=c("rep1","rep2","mean","rna","readme"),
  file=c("cerebellum_rep1.tar.gz","cerebellum_rep2.tar.gz",
         "cerebellum-mean-IF-intensity-4015cells.csv","transcriptomic-data.zip","readme.txt"),
  md5=c("758ebb152de837493a9c4d84471d62b4","411edf7e4ebcfaf6e6619c5c8d30c415",
        "e85349e1df902f6a785bca1f031f3b76","c29594d9ed0f4dfea67c0140c56050a1",
        "2909e381aa90291e67c95752a9c65a43"),
  bytes=c(2846258062,5280540324,526850,462448183,NA_real_))
deposit[,url:=paste0("https://zenodo.org/records/7693825/files/",file,"?download=1")]
scratch <- file.path(work,"scratch/polycomb/takei")
deposit[,present:=file.exists(file.path(ifelse(name %in% c("readme","mean"),study,scratch),file))]
print(deposit[,.(name,file,bytes,present)])
write_precise(deposit,file.path(out,"deposits.tsv"))
cat("Saved",nrow(records),"source identities in",out,"\n")

