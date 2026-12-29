# 29_sides/section_29s23_timing_figure_data.R
# Which comparisons link the between-site and within-site age results in the timing figure?
# Unit    one library pair, distance cell, age estimate or sensitivity interval
# Inputs  29h04 local H3K27me3 contrasts and 29s06 complete and restricted side comparisons
# Outputs 29_sides/tables/ timing plot and raw display rows, labels and coordinates
# From research/R in mariner_env run
# Rscript 29_sides/section_29s23_timing_figure_data.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_sides/tables"
timing <- "29_timing/tables"
bands <- c("inner","near","outer")
subsets <- c("complete","nonoverlap","within_gene")
scales <- c(plot="plot",raw="map30")

for (kind in names(scales)) {
  selected <- scales[[kind]]
  prefix <- file.path(timing,paste0("timing_",kind))
  samples <- fread(paste0(prefix,"_libraries.tsv.gz"))
  estimates <- fread(paste0(prefix,"_effects.tsv.gz"))
  paired <- fread(file.path(out,paste0("side_",kind,"_inference.tsv.gz")))

  # 29s23.1  Link a nominal animal pair within each age ----
  # These points compare different summits. Each group was selected
  # by the upper or lower quarter of the adult K36 response.
  libraries <- samples[mode==selected & population=="primary" & rule=="base" & summary=="ratio" & region=="local"]
  center <- estimates[mode==selected & population=="primary" & rule=="base" & summary=="ratio" & region=="local"]
  stopifnot(nrow(center)==1L,nrow(libraries)==16L,all(libraries$included))
  libraries[,x:=2.45*(stage=="adult")+(condition=="mut")+seq(-.145,.145,length.out=4L)[rep]]
  changes <- libraries[,.(y=mean(contrast[condition=="mut"])-mean(contrast[condition=="ctrl"])),by=stage]
  changes[,x:=.5+2.45*(stage=="adult")]
  print(changes)

  # 29s23.2  Keep the nomination band distinct from the response band ----
  # The diagonal reads both marks in the same interval. The rest
  # of the grid holds the selected sites and changes the readout.
  z <- paired[mode==selected & driver=="k36me2" & model=="local" & frac==.25 & measure=="ratio"]
  heat <- z[scope=="complete" & where %in% bands,.(region,where,adult)]
  heat[,c("x","y"):=list(match(where,bands),4L-match(region,bands))]
  heat[,bound:=max(.6,1.05*abs(min(adult)))]
  heat[,c("label","light","same"):=list(sprintf("%+.2f",adult),adult < -.65*bound,region==where)]
  stopifnot(nrow(heat)==9L,!anyDuplicated(heat,by=c("region","where")))

  # 29s23.3  Show paired-library limits for each age and the age difference ----
  # The first column comes from the between-site study. The next
  # three refer to opposite sides of the same complete intervals.
  refits <- z[region==where & scope %in% subsets]
  stopifnot(nrow(refits)==9L)
  cells <- rbind(center,refits[scope=="complete"],fill=TRUE)
  cells <- cells[match(c("local",bands),region)]
  by_age <- rbindlist(lapply(c("early","adult"),function(stage) {
    data.table(region=cells$region,stage=stage,x=0:3+if (stage=="early") -.135 else .135,
       effect=cells[[stage]],low=cells[[paste0(stage,"_low")]],high=cells[[paste0(stage,"_high")]])
  }))
  intervals <- refits[,.(scope,region,interaction,low,high)]
  intervals[,y:=3L-match(region,bands)+.18*(2L-match(scope,subsets))]
  print(intervals[scope=="complete"])
  path <- file.path(out,paste0("timing_",kind,"_"))
  write_precise(libraries,paste0(path,"libraries.tsv"))
  write_precise(changes,paste0(path,"changes.tsv"))
  write_precise(heat,paste0(path,"heat.tsv"))
  write_precise(by_age,paste0(path,"effects.tsv"))
  write_precise(intervals,paste0(path,"interactions.tsv"))
  cat("Saved four-panel inputs at",path,"\n")
}
