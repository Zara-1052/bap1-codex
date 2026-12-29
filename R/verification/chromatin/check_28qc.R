# verification/chromatin/check_28qc.R
# Exact order, marker counts and 16 QC ranges as displayed. Verify
# each of the 32 source ZIP percentages against the independent
# MultiQC HTML summary. No sequence processing from missing FASTQs.
# Working directory: research/R
# Rscript verification/chromatin/check_28qc.R

source("verification/chromatin/compare_tables.R")
root <- "28_prc2/tables"
reference <- "../reviews/opus_audit/genotype_sweep_chromatin"
original <- fread(file.path(reference,"genotype_chromatin_full.tsv"))[batch=="260522"]
counts <- fread(file.path(root,"marker_libraries.tsv"))
expected <- original[,.(source_id=library,antibody=mark,genotype=label,number=rep,core,Ldist,prom,R,flank_A,flank_B)]
compare_tables("28_panel_labels",counts[,names(expected),with=FALSE],expected,"source_id")
# Read pooled group pairs directly from the written study.
notes <- readLines("../investigations/prc2_panel/README.md")
rows <- grep("^\\| (ctrl|mut)_[12] \\| [0-9]+/",notes,value=TRUE)
stopifnot(length(rows)==4L)
extracted <- rbindlist(lapply(rows,function(row) {
  x <- strsplit(row," ",fixed=TRUE)[[1L]]
  values <- as.numeric(strsplit(x[4L],"/",fixed=TRUE)[[1L]])
  data.table(animal=sub("_","",x[2L]),core=values[1L],flank_A=values[2L])
}))
groups <- fread(file.path(root,"marker_groups.tsv"))
compare_tables("28_panel_pooled",groups[,.(animal,core,flank_A)],extracted,"animal")
measure <- fread(file.path(root,"alignments.tsv"))
individual <- fread(file.path(root,"fastqc.tsv"))
stopifnot(nrow(measure)==16L,nrow(individual)==32L,
          !anyDuplicated(individual,by=c("library","mate")),
          max(abs(individual$duplicate-individual$reported))<1e-10,
          identical(round(range(measure$total)/1e6,1),c(8,20.6)),
          identical(round(range(individual$duplicate)),c(16,34)),
          all(round(measure$percent_aligned,2)==measure$printed))
print(fread(file.path(root,"sequencing_ranges.tsv")))
cat("The earlier note's 2–5 control range excludes",
    counts[genotype=="ctrl" & (core<2L | core>5L),.N],"of eight actual control counts.\n")
cat("Earlier mutant range of 0–1 omits",
    counts[genotype=="mut" & core>1L,.N],"of eight mutant counts.\n")
cat("The 2.0 gate did not use marker counts.\n")
