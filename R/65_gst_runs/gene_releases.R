# 65_gst_runs/gene_releases.R
# The February laboratory annotation, its complete 65gd01 reannotation
# and the August full-peak annotation use different row identifiers.
# In all three, the reported interval is closed and one-based.
source("65_gst_exposure/local_inputs.R")
releases_dir <- file.path(run_tables,"gene_releases")
dir.create(releases_dir,recursive=TRUE,showWarnings=FALSE)
release_table <- function(file) read_gst(file,releases_dir)
release_peaks <- function(label) {
  x <- switch(label,feb_lab=gst_input(),feb_reannot=read_gst("annotation_feb.rds"),
              aug=read_gst("annotation_aug.rds"))
  fields <- c("seqnames","start","end","width","Conc","Fold","FDR","SYMBOL","annotation",
              "geneId","distanceToTSS","transcriptId")
  keep <- as.data.frame(x[fields])
  for (name in c("seqnames","SYMBOL","annotation","geneId","transcriptId"))
    keep[[name]] <- as.character(keep[[name]])
  keep$source_row <- seq_len(nrow(keep))
  stopifnot(!anyDuplicated(keep[key]),all(keep$width==keep$end-keep$start+1L),
            all(is.finite(keep$Conc)),all(is.finite(keep$Fold)),all(is.finite(keep$FDR)))
  keep
}
# A Fisher estimate and compatible interval are both conditional on
# the margins. These particular outputs use the default base R solver.
release_odds <- function(a,b,contrast) {
  stopifnot(!anyNA(a),!anyNA(b))
  cells <- matrix(c(sum(a & b),sum(a & !b),sum(!a & b),sum(!a & !b)),2,byrow=TRUE)
  test <- fisher.test(cells)
  data.frame(population="GST and CG measured, unique paired symbol interval",
      comparison=contrast,a_and_b=cells[1,1],a_only=cells[1,2],b_only=cells[2,1],neither=cells[2,2],
      n=sum(cells),OR=unname(test$estimate),CI_lo=test$conf.int[1],CI_hi=test$conf.int[2],p_value=test$p.value)
}
