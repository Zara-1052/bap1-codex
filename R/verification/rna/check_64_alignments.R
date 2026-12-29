# From research/R after 64g   Rscript verification/rna/check_64_alignments.R
source("verification/rna/atac_checks.R")
samples <- read64("libraries.tsv")
reads <- readRDS(file.path(tables64,"alignment_matrices.rds"))
info <- read64("read_qc.tsv")
mapped <- read64("idxstats_mapped.tsv",verify64)
checks <- list()
for (name in c("libsizes.tsv","identity_counts.tsv")) checks[[name]] <- compare64(name,atol=0,rtol=0)
checks$index <- compare_sheet(info[c("library","mapped","chrM_mapped")],mapped[c("library","mapped","chrM_mapped")],
                              "direct alignments and sorted index",atol=0,rtol=0)
changes <- list()
for (unit in c("reads","frags")) {
  path <- paste0("fc_",unit,".txt")
  target <- read64(paste0(path,".gz"),verify64,skip=1L)
  stopifnot(identical(names(target)[7:18],samples$bam),identical(rownames(reads[[unit]]),target$Geneid))
  matrix <- as.matrix(target[7:18])
  colnames(matrix) <- samples$library
  delta <- reads[[unit]]-matrix
  i <- which(delta!=0L,arr.ind=TRUE)
  if (nrow(i)) changes[[unit]] <- data.frame(unit,peak=target$Geneid[i[,1]],library=colnames(matrix)[i[,2]],
                                  recount=reads[[unit]][i],historical=matrix[i])
  checks[[unit]] <- compare_sheet(as.data.frame(reads[[unit]]),as.data.frame(matrix),unit,atol=0,rtol=0)
  summary <- read64(paste0(path,".summary"),verify64)
  stopifnot(identical(names(summary)[-1],samples$bam))
  reference <- t(as.matrix(summary[-1L]))
  colnames(reference) <- summary$Status
  record <- if (unit=="reads") with(info,data.frame(Assigned=assigned_records,Unassigned_Unmapped=unmapped,
       Unassigned_MappingQuality=low_mq,total=2*input_pairs)) else
    with(info,data.frame(Assigned=assigned_pairs,Unassigned_Unmapped=unmapped_pairs,
       Unassigned_MappingQuality=low_mq_pairs,total=input_pairs))
  record$Unassigned_NoFeatures <- with(record,total-Assigned-Unassigned_Unmapped-Unassigned_MappingQuality)
  cols <- setdiff(names(record),"total")
  checks[[paste0(unit,"_qc")]] <- compare_sheet(record[cols],as.data.frame(reference[,cols]),
      paste(unit,"unassigned"),atol=0,rtol=0)
  stopifnot(all(rowSums(reference)==record$total))
}
if (length(changes)) write_precise(do.call(rbind,changes),"verification/rna/64_alignment_differences.tsv")
print(read64("edge_effects.tsv"))
write_checks(do.call(rbind,checks),"verification/rna/64_alignments.tsv")
