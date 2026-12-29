# Rscript verification/external/check_46de.R
# Compare both builds' ordered coordinates, every two-base placement,
# orientation, file identity, phenotype and sample label, with no tolerance.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(2L)
ref <- "../investigations/ring_dna/results"
tables <- "46_ring_dna/tables"
base <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna")
checks <- list()
for (key in c("gu_checks","li_checks","li_methylc_sources","li_regions_bed","external_files",
              "mm9_checks","mm9_sites","reciprocal_lift","gu_alignment","TAB_sources","TAB_files")) {
  tab <- if (startsWith(key,"TAB")) "45_acquisition/tables" else tables
  archive <- if (startsWith(key,"TAB")) "../investigations/acquisition/results" else ref
  x <- read_tsv(file.path(tab,paste0(key,".tsv")))
  y <- read_tsv(file.path(archive,paste0(key,".tsv")))
  checks[[key]] <- compare_tables(x,y[names(x)],key)
}
source <- read_tsv(file.path(ref,"mm9_sites.tsv"))
old <- read_tsv(file.path(ref,"reciprocal_lift.tsv"))
for (chr in paste0("chr",1:19)) {
  sites <- readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))
  path <- file.path(base,paste0(chr,"_mm9.npy"))
  chain <- file.path(base,paste0(chr,"_align.tsv.gz"))
  target <- file.path(base,paste0(chr,"_target.bin"))
  stopifnot(digest::digest(file=path,algo="sha256")==source$digest[source$chrom==chr],
            tools::md5sum(chain)==old$md5[old$chr==chr],file.size(target)==4*length(sites$mm10))
  checks[[paste0(chr,"_reference")]] <- compare_tables(data.frame(pos=sites$mm9),
      data.frame(pos=read_npy(path)),paste0(chr,"_mm9"))
  checks[[paste0(chr,"_target")]] <- compare_tables(data.frame(pos=sites$mm10),
      data.frame(pos=readBin(target,integer(),n=length(sites$mm10),size=4L,endian="little")),paste0(chr,"_mm10"))
  checks[[chr]] <- compare_tables(sites$reciprocal,chain,chr)
}
save_comparison(do.call(rbind,checks),"verification/external/46de.tsv")
