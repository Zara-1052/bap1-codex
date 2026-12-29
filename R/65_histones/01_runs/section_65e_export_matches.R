# 65_histones/01_runs/section_65e_export_matches.R
# Which tested regions appear in the exported mutant gains and losses?
# Unit    A distinct chromosome-start-end key with a mark, genotype direction and file.
# Inputs  65c reports and sixteen BED files in the two laboratory export directories.
# Outputs 65_histones/01_runs/tables/{export_matches.tsv,export_keys.rds,export_omissions.tsv.gz}.
# From research/R run   Rscript 65_histones/01_runs/section_65e_export_matches.R

source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/tables"
base <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
runs <- readRDS(file.path(folder,"reports.rds"))
data.table::setDTthreads(1L)
tests <- list(
   "adult_DPA/default_summits/H2AK119ub"=c("adult_ub_original_401","adult_ub_v2_401","adult_ub_v3_401"),
   "adult_DPA/default_summits/adult_K27ac"="adult_ac_401",
   "adult_DPA/default_summits/adult_K27me3"="adult_me3_401",
   "P12_DPA/default_summits/P12_H3K27ac"=c("p12_ac_early_2025-05","p12_ac_08052025"),
   "P12_DPA/default_summits/P12_H3K27me3"=c("p12_me3_early_2025-05","p12_me3_08052025_CT"),
   "adult_DPA/fullpeak_summits/adult_H2AK119ub_fullpeak"="adult_ub_fullpeak_ap",
   "adult_DPA/fullpeak_summits/adult_H2AK119ub_v3_fullpeak"="adult_ub_fullpeak_ap",
   "P12_DPA/fullpeak_summits/P12_H2AK119ub_fullpeak"="p12_ub_250823_ap")

# 1. Start with the adult H2AK119ub gains. Treat the BED fields
# as file identifiers. Separately test changing only the start by
# one base in either direction and count repeated BED rows.
compare_export <- function(file,report,direction) {
  published <- read_bed(file.path(base,file))
  keys <- bed_key(published)
  shifted <- union(bed_key(transform(published,start=start-1L)),
                   bed_key(transform(published,start=start+1L)))
  d <- runs[[report]]$data
  selected <- d[d[[direction]],]
  labels <- bed_key(selected)
  auto <- !selected$chr %in% c("chrX","chrY","chrM") & !grepl("_",selected$chr,fixed=TRUE)
  key <- data.frame(row=selected$row,chr=selected$chr,start=selected$start,end=selected$end,
                    auto,export=match(labels,keys),shifted=labels %in% shifted)
  # Membership in genomic support differs from membership in a
  # differential call set. Keep both for the v3 interpretation.
  plotted <- data.frame(published,row=seq_len(nrow(published)),repeated=duplicated(keys),
        in_population=match(keys,bed_key(d)),in_selection=match(keys,labels))
  summary <- data.frame(file,report,direction,rows=nrow(published),distinct=length(unique(keys)),
       calls=nrow(selected),autosomal=sum(auto),exact=length(intersect(keys,labels)),
       start_shift=length(intersect(shifted,labels)),in_population=sum(!is.na(plotted$in_population)),
       absent_autosomes=sum(auto & is.na(key$export)),
       chromosomes=paste(tail(sort(unique(published$chr),method="radix"),3),collapse=","))
  list(summary=summary,regions=key,export=plotted)
}
example <- compare_export("adult_DPA/default_summits/H2AK119ub_up.bed","adult_ub_v2_401","up")
print(example$summary)
print(head(subset(example$regions,auto & is.na(export))))

# 2. Follow the same file key through both directions of every
# candidate comparison. Preserve omitted autosomal positions too.
records <- summaries <- omitted <- list()
for (stem in names(tests)) for (direction in c("up","down")) {
  file <- paste0(stem,"_",direction,".bed")
  for (run in tests[[stem]]) {
    key <- paste(file,run)
    result <- compare_export(file,run,direction)
    records[[key]] <- result
    summaries[[key]] <- result$summary
    missing <- subset(result$regions,is.na(export))
    if (nrow(missing)) omitted[[key]] <- data.frame(file,run,direction,missing)
  }
}
summary <- do.call(rbind,summaries)
print(summary[c("report","direction","calls","exact","in_population","absent_autosomes")],row.names=FALSE)
write_precise(summary,file.path(folder,"export_matches.tsv"))
write_precise(do.call(rbind,omitted),file.path(folder,"export_omissions.tsv.gz"))
saveRDS(records,file.path(folder,"export_keys.rds"))
cat("Saved exact joins and exclusions in",folder,"\n")
