# 97_contact_discussion/section_97d09_prevalence.R
# If most ubiquitin gains overlap A, are they enriched there?
# HTML 36. Unit is one tested mark interval, counted once per target.
# Inputs from 31a, b and d are workbook coordinates, compartment masks
# and the complete comparison families for 1C and S1F.
# Outputs in 97_contact_discussion/tables are A_members.tsv.gz,
# A_prevalence.tsv and panel_directions.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d09_prevalence.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
input <- "31_panels/tables"
tables <- "97_contact_discussion/tables"
books <- readRDS(file.path(input,"paper_peaks.rds"))
features <- readRDS(file.path(input,"panel_regions.rds"))
tests <- fread(file.path(input,"label_tests.tsv"))
units <- c(annotation="summit",full="full",live="archive_full")

# 1. Begin with every tested H2AK119ub interval, before selecting gains.
# At full width use the inclusive Peak_Start minus one for BED and keep
# Peak_End as the exclusive limit. The later lab version did not subtract
# one. The annotation used a different pair of columns.
assay <- books$adult$K119ub
arm <- features$targets$adult$by_bin$A_cmpt
members <- rbindlist(lapply(units,function(shape) {
  x <- peak_regions(assay,shape)
  x[,excluded:=hits(x,features$mask)]
  x[,in_A:=hits(x,arm)]
  x
}),idcol="geometry")
print(members[source_row==members[geometry=="full" & !excluded & up & in_A,source_row][1]])
write_precise(members,file.path(tables,"A_members.tsv.gz"))

# 2. A peak that overlaps multiple A bins contributes one hit. The
# reference group contains the remaining tested peaks, including losses.
frequencies <- members[excluded==FALSE,.(n=sum(up),n_A=sum(up & in_A),
   other_n=sum(!up),other_A=sum(!up & in_A)),by=geometry]
frequencies[,gain_percent:=100*n_A/n]
frequencies[,other_percent:=100*other_A/other_n]
frequencies[,log2OR:=log_odds(n_A,n,other_A,other_n)]
print(frequencies)
write_precise(frequencies,file.path(tables,"A_prevalence.tsv"))

# 3. The original direction check used four early and six adult target
# families. TAD invariant was outside this particular comparison. Compare
# both widths with all remaining tested intervals for each age and mark.
cells <- tests[panel %in% c("1C","S1F") & geometry %in% names(units) &
               TargetSet!="TAD_invariant",
  .(stage,query=QuerySet,target=TargetSet,geometry,n=n_query,hits=observed,
    other_n=n_universe-n_query,other_hits=n_target_in_universe-observed)]
cells[,log2OR:=log_odds(hits,n,other_hits,other_n)]
check <- dcast(cells,stage+query+target~geometry,value.var="log2OR")
check[,changed_sign:=sign(annotation)!=sign(full)]
check[,changed_again:=sign(full)!=sign(live)]
print(check[,.(cells=.N,reversed=sum(changed_sign),later=sum(changed_again)),by=stage])
write_precise(cells,file.path(tables,"panel_directions.tsv"))
cat("Saved compartment frequencies and the geometry comparison in",tables,"\n")
