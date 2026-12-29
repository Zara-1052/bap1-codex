# From research/R   Rscript verification/rna/check_63m4.R
source("verification/rna/retention_checks.R")
v <- file.path(study,"verify")
target <- read.delim(file.path(v,"v_marker_tss.tsv"),header=FALSE,col.names=c("gene","chrom","tss"))
checks <- list(starts=compare_sheet(read_tsv(tables,"marker_tss"),target,"GENCODE vM25 TSS"))
for (name in c("atac_markers","atac_composition")) {
  observed <- read_tsv(tables,name)
  file <- if (name=="atac_markers") "v_atac_markers" else "v_atac_markers_composition"
  expected <- read.delim(file.path(v,paste0(file,".tsv")),skip=1)
  for (field in names(observed)[vapply(observed,is.double,TRUE)]) {
    pattern <- if (name=="atac_markers") "%.3f" else "%.1f"
    observed[[field]] <- as.numeric(sprintf(pattern,observed[[field]]))
  }
  checks[[name]] <- compare_sheet(observed,expected,name,atol=0,rtol=0)
}
headers <- readLines(file.path(v,"v_atac_headers.log"))
new_headers <- readLines(file.path(tables,"atac_headers.txt"))
# Only normalize the executable prefix of the command reading headers.
original_headers <- function(lines) sub("CL:/data2/codex/work/environments/mariner_env/bin/samtools view -H",
  "CL:samtools view -H",grep("^== |^@PG",lines,value=TRUE),fixed=TRUE)
stopifnot(identical(original_headers(headers),original_headers(new_headers)))
lanes <- read_tsv(tables,"atac_lanes")
old_lanes <- trimws(grep("^ +[0-9]+ ",headers,value=TRUE))
old_prop <- grep("^ATAC.* total_mapped ",headers,value=TRUE)
stopifnot(identical(paste(lanes$reads,lanes$lane),old_lanes),
          identical(with(lanes,sprintf("%s total_mapped %d chrX_frac %.5f chrY_frac %.6f",library,
              idx_mapped,chrX_frac,chrY_frac)),old_prop))
old <- subset(read.delim("../investigations/noncg/results/puc19_summary.tsv"),assay=="ATAC")
old$set <- ifelse(old$sample=="ATACmut1","mut1",ifelse(old$genotype=="ctrl","controls","mut2-6"))
totals <- aggregate(cbind(junction20,pairs)~set,old,sum)
totals$per_million <- totals$junction20/totals$pairs*1e6
checks$junctions <- compare_sheet(read_tsv(tables,"atac_junctions"),totals,"pUC19 totals")
write_checks(do.call(rbind,checks),"verification/rna/63m4.tsv")
