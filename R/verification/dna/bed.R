# Rscript verification/dna/bed.R
# Independent BED import. Compare every restored gene back to the
# original GTF and every peak to the original DiffBind column choice.
suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
})
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
folder <- "07_regional_counts/bed"
genes <- import(file.path(repos,"mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"),
                format = "gtf", feature.type = "gene")
genes <- genes[genes$gene_type == "protein_coding" & as.character(seqnames(genes)) %in% paste0("chr",1:19)]
key <- function(g) paste(seqnames(g), start(g), end(g), sep = "/")
result <- list()
for (age in c("adult","P12")) for (unit in c("genes","peaks")) {
  label <- paste(age, unit, sep = "_")
  ranges <- import(file.path(folder, paste0(label, ".bed.gz")), format = "BED")
  original <- import(file.path("../reviews/final/coordinates", paste0(label, ".bed.gz")), format = "BED")
  annotated <- read.delim(file.path(folder, paste0(label, "_regions.tsv.gz")))
  stopifnot(nrow(annotated) == length(ranges), all(as.character(seqnames(ranges)) == paste0("chr", annotated$Chromosome)),
            all(start(ranges) == annotated$Start + 1L), all(end(ranges) == annotated$End))
  if (unit == "genes") {
    i <- match(ranges$name, genes$gene_id)
    stopifnot(!anyNA(i), !anyDuplicated(i), all(key(genes[i]) == key(ranges)),
              all(annotated$Name == genes$gene_name[i]))
  } else {
    source <- if (age == "P12")
      file.path(lab,"workdir/DPA/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results_ap.txt") else
      file.path(repos,"mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
    raw <- read.delim(source)
    shape <- if (age == "P12") "Summit" else "Peak"
    id <- do.call(paste, c(raw[paste0(shape,"_",c("Chr","Start","End"))], sep = "/"))
    j <- match(key(ranges), id)
    group <- with(raw, ifelse(FDR >= .05, "K119ub_Invariant", ifelse(Fold > 0, "K119ub_Up", "K119ub_Down")))
    stopifnot(!anyNA(j), !anyDuplicated(key(ranges)), all(group[j] == ranges$name),
              all(annotated$Annotation == ranges$name))
  }
  result[[label]] <- data.frame(label, n = length(ranges), key_changes = sum(key(ranges) != key(original)),
                                label_changes = sum(ranges$name != original$name))
}
report <- do.call(rbind, result)
print(report)
data.table::fwrite(report, "verification/dna/bed.tsv", sep = "\t")
stopifnot(all(report$key_changes == 0), all(report$label_changes == 0))
